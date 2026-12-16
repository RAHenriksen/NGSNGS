#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cmath>
#include <algorithm>
#include "sampling.h"

#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <zlib.h>
//#include <htslib/thread_pool.h>

#include <pthread.h>

#include "mrand.h"
#include "briggs_roche.h"
#include "briggs_illumina.h"
#include "mismatch_profile.h"
#include "fraglen.h"
#include "thread_generation.h"
#include "sample_qscores.h"
#include "fasta_sampler.h"
#include "add_indels.h"
#include <vector>
#include "NGSNGS_misc.h"

#define MAXBINS 100
extern int refToInt[256];
extern char NtComp[5];
extern const char *bass;


pthread_mutex_t write_mutex = PTHREAD_MUTEX_INITIALIZER;

// a read with more than this fraction of N is discarded, e.g. one from a gap in the reference
#define MAX_N_FRACTION 0.05

static inline bool is_n(char base){
  return base=='N' || base=='n';
}

static int too_many_n(const char *seq){
  int len = strlen(seq), n = 0;
  for(int i=0;i<len;i++)
    n += is_n(seq[i]);
  return n > MAX_N_FRACTION*len;
}

// fragments a thread draws in a row without a read before it stops: a reference or regions of only N
// give none, as fragments with N at both ends and reads with too many N are discarded
#define MAX_DRAWS_WITHOUT_READ 100000

// first size of the per-thread sequence buffers; they double from here when a longer fragment comes
#define INITIAL_BUFFER_SIZE 1024

/*
  grow_zeroed - makes *buf hold at least need bytes. The buffer only grows (doubling), so this
  allocates a handful of times per thread however many reads are simulated. The contents are
  discarded when it grows: call it only where the buffer holds nothing that is still needed.
  The buffer is all zero after growing, which the callers rely on for the string terminator.
*/
static void grow_zeroed(char **buf,size_t *cap,size_t need){
  if(need <= *cap)
    return;
  size_t newcap = *cap ? *cap : INITIAL_BUFFER_SIZE;
  while(newcap < need)
    newcap *= 2;
  free(*buf);
  *buf = (char*) calloc(newcap,1);
  if(*buf == NULL)
    die("Could not allocate %zu bytes for a sequence of length %zu",newcap,need-1);
  *cap = newcap;
}

// grow_zeroed for n buffers that share one size; returns the new size
static size_t grow_all_zeroed(char **bufs[],int n,size_t cap,size_t need){
  size_t newcap = cap;
  for(int i=0;i<n;i++){
    newcap = cap;
    grow_zeroed(bufs[i],&newcap,need);
  }
  return newcap;
}

static char complement_base(char b){
  switch(b){
  case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
  case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
  default: return 'N';
  }
}

// -meth/-udg: the methylated C of a molecule, and the bases next to its ends for the CpG counts of the log
struct meth_context{
  std::vector<unsigned char> mask;
  char second[4], second_last[4]; // per product as in Sampling_threads: the second base and the one before the last
};

/*
  meth_prepare - marks the methylated C of the molecule frag (L bases, on its strand: reverse is 1 if it
  is the reverse complement of chrseq[posB,posE)), from the bases next to it in the genome. Kept out of
  Sampling_threads, which is not slowed down without -meth.
*/
static void __attribute__((noinline)) meth_prepare(meth_context *mc,const methylation_t *meth,const char *frag,int L,
                                                   const char *chrseq,int posB,int posE,size_t chr_end,int simmode,
                                                   int reverse,mrand_t *mr){
  // the bases next to the fragment ('N' at the ends of a linear sequence or region)
  char before = 'N', after = 'N';
  if(posB > 0)
    before = chrseq[posB-1];
  else if(simmode == 1)
    before = chrseq[chr_end-1];
  if((size_t)posE < chr_end)
    after = chrseq[posE];
  else if(simmode == 1)
    after = chrseq[posE-chr_end];
  if(reverse){
    char b = complement_base(after);
    after = complement_base(before);
    before = b;
  }
  if(mc->mask.size() < (size_t)L)
    mc->mask.resize(L);
  methylation_mask(frag,L,before,after,meth->fraction,mr,mc->mask.data());
  // F0 and F2 are the molecule as frag is, F1 and F3 its reverse complement
  char second = L > 1 ? frag[1] : 'N', second_last = L > 1 ? frag[L-2] : 'N';
  mc->second[0] = mc->second[2] = second;
  mc->second_last[0] = mc->second_last[2] = second_last;
  mc->second[1] = mc->second[3] = complement_base(second_last);
  mc->second_last[1] = mc->second_last[3] = complement_base(second);
}

// bam_set1, and an error if it fails (it used to be ignored, and the record lost); the read name
// length is checked before the run (check_read_name_length), so this is a last resort
static void bam_set1_or_die(bam1_t *bam,size_t l_qname,const char *qname,uint16_t flag,int32_t tid,
                            hts_pos_t pos,uint8_t mapq,size_t n_cigar,const uint32_t *cigar,int32_t mtid,
                            hts_pos_t mpos,hts_pos_t isize,size_t l_seq,const char *seq,const char *qual,size_t l_aux){
  if(bam_set1(bam,l_qname,qname,flag,tid,pos,mapq,n_cigar,cigar,mtid,mpos,isize,l_seq,seq,qual,l_aux) < 0)
    die("Could not make the sam/bam/cram record of read %.60s...",qname);
}

void* Sampling_threads(void *arg) {
  /*
  Sampling_threads - create sampling threads
  */

  //casting my struct as arguments for the thread creation
  Parsarg_for_Sampling_thread *struct_obj = (Parsarg_for_Sampling_thread*) arg;
  struct_obj->EndDamage = end_damage_t();

  // local thread seeed ensuring each thread have a local seed 
  int64_t loc_seed = struct_obj->threadseed+struct_obj->threadno;
  // seeds that fitted the old 32-bit seed (-s up to 2147483) give the thread seed they always gave
  if(struct_obj->threadseed >= INT32_MIN && struct_obj->threadseed <= INT32_MAX)
    loc_seed = (uint32_t) ((uint32_t) struct_obj->threadseed + (uint32_t) struct_obj->threadno);
  
  // allocate memory for random sampling structure used for sampling with Alias method
  mrand_t *rand_alloc = mrand_alloc(struct_obj->rng_type,loc_seed);

  // Create character array for sequence and quality scores for first and second read in paired-end reads.
  // They grow with the fragments drawn (grow_zeroed), so there is no upper limit on the fragment length;
  // everything past the current string is kept zero, which the strncpy calls below rely on.
  char READ_ID[512];
  char *FragmentSequence = NULL;
  size_t FragCap = 0;
  grow_zeroed(&FragmentSequence,&FragCap,INITIAL_BUFFER_SIZE);

  char *seq_r1 = NULL, *seq_r2 = NULL, *qual_r1 = NULL, *qual_r2 = NULL;
  char **ReadBufs[4] = {&seq_r1,&seq_r2,&qual_r1,&qual_r2};
  size_t ReadCap = grow_all_zeroed(ReadBufs,4,0,INITIAL_BUFFER_SIZE); // the size of all four

  // the four strands of the non-biotin Briggs model, reused for every fragment
  char *BriggsBuf[4] = {NULL,NULL,NULL,NULL};
  char **BriggsBufs[4] = {&BriggsBuf[0],&BriggsBuf[1],&BriggsBuf[2],&BriggsBuf[3]};
  size_t BriggsCap = 0;
  if(struct_obj->DoNonBiotin)
    BriggsCap = grow_all_zeroed(BriggsBufs,4,0,INITIAL_BUFFER_SIZE);
  // -meth/-udg: the methylated C of the molecule (methylation.h)
  meth_context MethCtx;

  // a read is at most the fragment (or the cycle length when padded with a poly-N tail) plus an adapter
  size_t AdapterLen = 0;
  if(struct_obj->AddAdapt){
    AdapterLen = strlen(struct_obj->Adapter_1);
    if(PE==struct_obj->SeqType)
      AdapterLen = std::max(AdapterLen,strlen(struct_obj->Adapter_2));
  }

  // change quality offset depending on output format
  int ErrProbTypeOffset = 0;
  if (struct_obj->OutputFormat==fqT || struct_obj->OutputFormat==fqgzT){ErrProbTypeOffset=33;}
    
  // buffer length used when storing sequencing reads in outoul files
  size_t BufferLength = struct_obj -> BufferLength;
  
  // Create my Kstrings used for saving the sequencing reads to the output files
  kstring_t *fqs[2];
  for(int i=0;i<2;i++){
    fqs[i] =(kstring_t*) calloc(1,sizeof(kstring_t));
    fqs[i]->s = NULL;
    fqs[i]->l = fqs[i]->m = 0;
  }
  
  //Generating kstring for potential records of the stochastic indels
  indel_dump_t IndelDump = {}; // the -DumpIndel record of the current fragment
  // the alignment of the fragment after the indels against the reference ('M', 'I', 'D' per column),
  // for the CIGAR of sam/bam/cram output; empty when the fragment has no indels
  kstring_t IndelCols = {0,0,NULL};
  kstring_t *indel;
  
  indel =(kstring_t*) calloc(1,sizeof(kstring_t));
  indel->s = NULL;
  indel->l = indel->m = 0;
 
  // Desired sequencing reads
  size_t reads = struct_obj -> reads;
  // thread specific reads
  size_t localread = 0;
  // global number of sequencing reads ensuring it does increase above input reads (-r)
  size_t current_reads_atom = 0;
  // the RID of the read names: the number of the fragment in this thread, so T<thread>_RID<n> is unique;
  // the PCR duplicates of a fragment (-dup) share it
  size_t fragment_id = 0;
  // calculate the value of reads for every print statement 
  int modulovalue;
  if (reads > 1000000){
    modulovalue = 10;
  }
  else{ 
    modulovalue = 1;
  }
  size_t moduloread = reads/modulovalue;

  char *chr; //this is an unallocated pointer to a chromosome name, eg chr1, chrMT etc


  // sample fragments of the original molecule
  double lenpar1 = struct_obj->LengthType==0 ? struct_obj->FixedSize : struct_obj->distparam1;
  fraglen_t *sf = fraglen_alloc(struct_obj->LengthType,lenpar1,struct_obj->distparam2,struct_obj->No_Len_Val,struct_obj->FragFreq,struct_obj->FragLen,struct_obj->rng_type,loc_seed);
  

  int sampled_skipped = 0;
  int whileiter=0;
  int too_short_in_a_row = 0; // consecutive draws where the region was shorter than the fragment
  int draws_without_read = 0;  // consecutive draws that gave no read
  size_t reads_at_last_draw = 0;

  // sampling DNA molecules and simulate sequencing reads  
  while (current_reads_atom < reads && !caught_signal.load(std::memory_order_relaxed)){
    whileiter++;
    if(current_reads_atom != reads_at_last_draw){
      reads_at_last_draw = current_reads_atom;
      draws_without_read = 0;
    }
    else if(++draws_without_read >= MAX_DRAWS_WITHOUT_READ)
    {
      // the reasons a fragment gives no read: N, and with -indel deletions that leave it too short
      // (DelProb 1 deletes all but one base); the message used to blame the N only
      if(struct_obj->DoIndel)
        die("No read in %d fragments in a row: the reference (or the regions of -bed) is all or nearly all N, or the deletions of -indel leave the reads shorter than %d bases. Fragments with N at both ends, reads with more than %.0f%% N and reads shorter than %d bases are discarded.",MAX_DRAWS_WITHOUT_READ,MIN_READ_LENGTH,MAX_N_FRACTION*100,MIN_READ_LENGTH);
      die("No read in %d fragments in a row: the reference (or the regions of -bed) is all or nearly all N. Fragments with N at both ends and reads with more than %.0f%% N are discarded.",MAX_DRAWS_WITHOUT_READ,MAX_N_FRACTION*100);
    }

    //sample fragmentlength
    int fraglength = 0;
    fraglength = fraglen_draw(sf); 

    if(fraglength < struct_obj->lowerlimit){
      if (struct_obj->LengthType>=2){
        int redraws = 0;
        while (fraglength < struct_obj->lowerlimit) {
          if(++redraws >= MAX_DRAWS_WITHOUT_READ)
            die("No fragment of at least %d bases (-ll) in %d draws from the length distribution (-ld): give a distribution with longer fragments or a lower -ll (not below 30).",struct_obj->lowerlimit,MAX_DRAWS_WITHOUT_READ);
          fraglength = fraglen_draw(sf);
        }
      }
      else{
        fraglength = struct_obj->lowerlimit;
      }
    }
    int fragmentLength;

    //maxbases is the number of nucleotides we will work with. set this to minimum of bases sequenced or fragment length. if output is fasta then length is simply the entire fragment
    int maxbases = 0;
    int cyclelength = 0;
    // fasta, and -qs without -cl: a read is the whole fragment, also after indels
    int whole_fragment = struct_obj->OutputFormat==faT ||struct_obj->OutputFormat==fagzT || (struct_obj->FixedQual_r1r2 > 0 && struct_obj->qsreadcycle==0);
    //fprintf(stderr,"Max length %d \t and cycle length %d \n",maxbases,cyclelength);
    if (whole_fragment){
      //fprintf(stderr,"ARE WE IN THE FA LOOP?\n");
      cyclelength = fraglength;
      maxbases = fraglength;
    }
    else{
      cyclelength = struct_obj->maxreadlength;
      maxbases = std::min(fraglength,cyclelength);
    }

    // Selecting genomic start position across the generated contiguous contigs for which to extract 
    int chr_idx = -1;
    int posB = 0; int posE = 0;
    //get shallow copy of chromosome, offset into, is defined by posB, and posE
    size_t chr_end;
    char *chrseq = sample(struct_obj->reffasta,rand_alloc,&chr,chr_idx,posB,posE,fraglength,chr_end,struct_obj->simmode);
    if(chrseq == NULL){
      // the region is shorter than the fragment: draw a new fragment length and region
      if(++too_short_in_a_row >= 10000)
        die("No reference sequence or region is long enough for the fragment lengths (tried 10000 times). Use shorter fragments (-l, -lf, -ld) or larger regions.");
      continue;
    }
    too_short_in_a_row = 0;

    // make room for the fragment and its terminator; the previous fragment is no longer needed
    if((size_t)fraglength+1 > FragCap)
      grow_zeroed(&FragmentSequence,&FragCap,(size_t)fraglength+1);

    //extracting a biological fragment of the reference genome
    if(struct_obj->simmode == 1){
      // circular simulations, where sequencing reads can extend beyond the end chromosome end coordinate to continue at the start coordinate 
      
      if((size_t)posE>chr_end){
        //breakpoint reads
        fragmentLength = fraglength;
        assert(fragmentLength>20);

        size_t segment1_start = posB;
        size_t segment1_length = chr_end-posB;
        size_t segment2_start = 0;
        size_t segment2_length = posE-chr_end; 

        memset(FragmentSequence,0,strlen(FragmentSequence));
        // Copy first segment - end of the chromosome 
        strncpy(FragmentSequence, chrseq + segment1_start, segment1_length);
        // Copy second segment to the correct position - start of the chromosome
        strncpy(FragmentSequence + segment1_length, chrseq + segment2_start, segment2_length);
      }
      else{
        // linear fragment
        fragmentLength=posE-posB;
        assert(posE>=posB&&fragmentLength>20);
        memset(FragmentSequence,0,strlen(FragmentSequence));
        strncpy(FragmentSequence,chrseq+(posB),fraglength);
      }
    }
    else{
      //linear simulation
      fragmentLength=posE-posB;
      assert(posE>=posB&&fragmentLength>20);
      memset(FragmentSequence,0,strlen(FragmentSequence));
      strncpy(FragmentSequence,chrseq+(posB),fraglength); // same orientation as reference genome 5' -------> FWD -------> 3'
    }
    // strncpy does not terminate a full copy, and indels on an earlier fragment can leave bytes after its end
    FragmentSequence[fraglength] = '\0';

    int skipread = 0; // Initialize skipread to 0

    // assuming original fragments with N at first and last position is more likely to originate from heterochromatin regions fully consisting of N
    if(is_n(FragmentSequence[0]) && is_n(FragmentSequence[fragmentLength-1])){
      skipread = 1;
      memset(FragmentSequence,0,strlen(FragmentSequence));
      sampled_skipped++;
      continue;
    }

    // The RID used to be this random number (rand_val_id*(fraglength+reads so far)), which was not unique:
    // reads from the same position on a small genome or a capture region got the same name (issue #50).
    // It is still drawn, but NOT used, only so the random numbers after it, and so the simulated reads,
    // stay the same as before for a given seed. Removing it changes every simulated read.
    double rand_val_id = mrand_pop(rand_alloc);
    (void) rand_val_id;
    size_t rid = fragment_id++;

    int strandR1 = mrand_pop(rand_alloc)>0.5?0:1;

    // Sequence modification flags
    int FragMisMatch = 0;
    int has_seqerr = 0;    
    int has_indels = 0;

    IndelCols.l = 0;
    // Simulate insertions and deletions
    if(struct_obj->DoIndel){
      double pars[4] = {struct_obj->IndelFuncParam[0],struct_obj->IndelFuncParam[1],struct_obj->IndelFuncParam[2],struct_obj->IndelFuncParam[3]};

      int ops[2] ={0,0};
      // insertions can make the fragment longer; apply_indels grows the buffer as needed
      kstring_t frag = {strlen(FragmentSequence),FragCap,FragmentSequence};
      // a read of the whole fragment reads every base, so every base can get an indel (readlength 0)
      apply_indels(rand_alloc,&frag,NULL,0,pars,whole_fragment ? 0 : struct_obj->maxreadlength,
                   struct_obj->SAMout ? &IndelCols : NULL,&IndelDump,ops);
      FragmentSequence = frag.s;
      FragCap = frag.m;
      if(ops[0] == 0 && ops[1] == 0)
        IndelCols.l = 0;
      
      //create the flag illustrating the indels
      if (ops[0] > 0 && ops[1] == 0){
        has_indels = 1;
      }
      else if (ops[0] == 0 && ops[1] > 0){
        has_indels = 2;
      }
      else if (ops[0] > 0 && ops[1] > 0){
        has_indels = 3;
      }
      // the fragment has a new length; the reads and the deamination below use it
      int IndelFragLen = strlen(FragmentSequence);
      maxbases = whole_fragment ? IndelFragLen : std::min(IndelFragLen,struct_obj->maxreadlength);
      fragmentLength = IndelFragLen;
    }

    if (strandR1 == 1){
      // 5' -------> REV -------> 3'
      ReversComplement(FragmentSequence);
    }

    // Mismatch matrix input file (-mf): its 5' and 3' rows are for the ends of the molecule,
    // so they are applied after the fragment is turned into the molecule of its strand
    if(struct_obj->mismatch != NULL){
      FragMisMatch = mismatch_profile_apply(FragmentSequence,strlen(FragmentSequence),rand_alloc,struct_obj->mismatch);
    }

    // make room for the reads; the read buffers are all zero between reads, so nothing is lost
    size_t ReadNeed = std::max((size_t)maxbases+AdapterLen,(size_t)std::max(struct_obj->maxreadlength,0))+1;
    if(ReadNeed > ReadCap)
      ReadCap = grow_all_zeroed(ReadBufs,4,ReadCap,ReadNeed);

    char *FragRes[4];

    //Simulate postmortem damage
    int ReadDeam = 0;
    char undamaged_first[4], undamaged_last[4]; // the ends of each product before the damage
    // -meth/-udg: the methylated C of the molecule as it is damaged
    const unsigned char *meth_mask = NULL;
    if(struct_obj->Meth && (struct_obj->DoNonBiotin || struct_obj->DoBiotin)){
      meth_prepare(&MethCtx,struct_obj->Meth,FragmentSequence,fragmentLength,chrseq,posB,posE,chr_end,
                   struct_obj->simmode,strandR1 == 1,rand_alloc);
      meth_mask = MethCtx.mask.data();
    }
    int Groupshift = 0;
    int FragTotal = 4;
    int iter = 1; //iterating through all fragments
    if(struct_obj->DoNonBiotin){
      // Deletions can leave one base. No pair of overhangs can satisfy
      // left + right <= length - 2, and this read would be discarded anyway.
      if(fragmentLength < 2)
        continue;
      //For the none-biotin briggs model we need to store 4 fragments with slightly different deaminations patterns
      if((size_t)fragmentLength+1 > BriggsCap)
        BriggsCap = grow_all_zeroed(BriggsBufs,4,BriggsCap,(size_t)fragmentLength+1);
      // briggs_illumina copies fragmentLength bases into each and relies on the terminator after them
      for(int i=0;i<FragTotal;i++){
        FragRes[i] = BriggsBuf[i];
        memset(FragRes[i],'\0',fragmentLength+1);
      }

      // simulate PMD to the original fragment and return the boolean value 
      ReadDeam=briggs_illumina(FragmentSequence, fragmentLength, 
        struct_obj->BriggsParam[0],
        struct_obj->BriggsParam[1],
        struct_obj->BriggsParam[2],
        struct_obj->BriggsParam[3],rand_alloc,FragRes,struct_obj->Meth,meth_mask);
      // the ends of the four products before the damage: F0 and F2 are the molecule as FragmentSequence
      // is (on strand strandR1), F1 and F3 its reverse complement (the other strand)
      char first = FragmentSequence[0], last = FragmentSequence[fragmentLength-1];
      undamaged_first[0] = undamaged_first[2] = first;
      undamaged_last[0] = undamaged_last[2] = last;
      undamaged_first[1] = undamaged_first[3] = complement_base(last);
      undamaged_last[1] = undamaged_last[3] = complement_base(first);
      
      if (struct_obj->Duplicates == 1){
        //keep one fragment out of the 4 possible
        Groupshift = (int)(mrand_pop(rand_alloc) * 4);
        FragTotal = Groupshift+1;
      }
      else if (struct_obj->Duplicates == 2){
        // keep one pair of the deaminated fragments following blunt-end repair
        Groupshift = mrand_pop(rand_alloc)>0.5?0:1; 
        iter = 2;
      }      
    }
    else if(struct_obj->DoBiotin){
      // use deamination with the 454 roche sequencing platform
      FragTotal = 1;
      FragRes[0] = FragmentSequence;
      undamaged_first[0] = FragmentSequence[0];
      undamaged_last[0] = FragmentSequence[fragmentLength-1];
      ReadDeam = briggs_roche(FragRes[0],fragmentLength,struct_obj->BriggsParam[0],struct_obj->BriggsParam[1],
                               struct_obj->BriggsParam[2],struct_obj->BriggsParam[3],rand_alloc,struct_obj->Meth,meth_mask);
    }
    else{
      // This is for the none-deaminated data if we want PCR duplicates. Consider extending this to be probability of duplicate - check it works
      FragTotal = 1;//struct_obj->Duplicates;
      for (int i = 0; i < FragTotal; i++){
        FragRes[i] = FragmentSequence;
      }
    }

    // copy part of the DNA molecule into sequencing reads for both single-end and paired-end;
    // stop at -r, also within the PCR duplicates (-dup) of the last molecule
    for (int FragNo = 0+Groupshift; FragNo < FragTotal && current_reads_atom < reads; FragNo+=iter){
      qual_r1[0] = qual_r2[0] = seq_r1[0] = seq_r2[0] = '\0';

      // FragRes[FragNo] is the molecule from its 5' to its 3' end, on either strand: read 1 is its
      // first bases, and read 2 is its last bases (reverse complemented below), so the reads of a
      // pair face each other (FR). This used to be the other way round for the reads of strand 1,
      // which then came from the 3' end of the molecule when it was longer than the read.
      strncpy(seq_r1,FragRes[FragNo],maxbases);
      if(PE==struct_obj->SeqType)
        strncpy(seq_r2,FragRes[FragNo]+(fragmentLength-maxbases),maxbases);
    
      // discard the read (both reads of a pair) if more than MAX_N_FRACTION of a read is N, as wgsim -A
      if(too_many_n(seq_r1) || (PE==struct_obj->SeqType && too_many_n(seq_r2)))
        skipread = 1;
      
      // reset the sequencing and quality strings
      if(skipread==1){
        sampled_skipped++;
        memset(qual_r1, 0, ReadCap); 
        memset(qual_r2, 0, ReadCap);
        memset(seq_r1, 0, ReadCap);
        memset(seq_r2, 0, ReadCap);
        continue;
      }

      // discard reads below low limit
      if(strlen(seq_r1) < MIN_READ_LENGTH)
        continue;

      // the deamination at the ends of the molecules that are written out
      if(struct_obj->DoNonBiotin || struct_obj->DoBiotin)
        count_end_damage(&struct_obj->EndDamage,undamaged_first[FragNo],undamaged_last[FragNo],FragRes[FragNo],fragmentLength);
      if(struct_obj->Meth && (struct_obj->DoNonBiotin || struct_obj->DoBiotin))
        count_end_damage_cpg(&struct_obj->EndDamage,undamaged_first[FragNo],MethCtx.second[FragNo],
                             MethCtx.second_last[FragNo],undamaged_last[FragNo],FragRes[FragNo],fragmentLength);
      
      //generating sam output information
      int SamFlags[2] = {-1,-1}; //flag[0] is for read1, flag[1] is for read2
      if(struct_obj->DoNonBiotin){
        //fprintf(stderr,"SAMPLING DO BRIGGS\t FRAG %d\n",FragNo);
        // F0 and F2 are on the strand of the molecule (strandR1), F1 and F3 on the other one. F0 and F2
        // used to be on + always, as the molecule was turned back to + by briggs_illumina
        int on_plus = (FragNo==0||FragNo==2) == (strandR1 == 0);
        if (on_plus){
          // the first duplicate pair for the PCR duplicates

          //The sequences are equal to the reference
          if (SE==struct_obj->SeqType){
            // R1  5' |---R1-->|--FWD------------> 3'
            //     3' |-----------REV------------> 3'
            SamFlags[0] = 0; // Forward strand
          }
          else if (PE==struct_obj->SeqType){
            // R1  5' |---R1-->|--FWD------------> 3'
            // R2  3' ------------REV---|<--R2---| 5'
            SamFlags[0] = 99;  // paired, proper pair, mate reverse strand, first in pair
            SamFlags[1] = 147; // paired, proper pair, read reverse strand, second in pair
            ReversComplement(seq_r2);
          }
        }
        else{
          // the second duplicate pair for the PCR duplicates

          //The sequences are reverse complementary of the original reference orientation
          if (SE==struct_obj->SeqType){
            // R1  5' |-----------FWD------------> 3'
            //     3' |---R1-->|--REV------------> 3'
            SamFlags[0] = 16;
          }
          else if (PE==struct_obj->SeqType){
            //R2  5' ------------FWD---|<--R2---| 3'  
            //R1  3' |---R1-->|--REV------------> 5'
            SamFlags[0] = 83;  // paired, proper pair, read reverse strand, first in pair
            SamFlags[1] = 163; // paired, proper pair, mate reverse strand, second in pair
            ReversComplement(seq_r2);
          }
        }
      }
      else{
        // without any duplicates less reverse complement is necessary
        if (SE==struct_obj->SeqType){
          if (strandR1 == 0)
            SamFlags[0] = 0;
          else if (strandR1 == 1){
            SamFlags[0] = 16;
          }
        }
        if (PE==struct_obj->SeqType){
          if (strandR1 == 0){
            SamFlags[0] = 99;
            SamFlags[1] = 147;
          }
          else if (strandR1 == 1){
            SamFlags[0] = 83;
            SamFlags[1] = 163;
          }
          ReversComplement(seq_r2);
        }
      }
      //so now everything is on 5->3 and some of them will be reverse complement to referene
      //now everything is the same strand as reference, which we call plus/+

      // Create the sequencing read ID - and it depends on the simulate mode
      if(struct_obj->bedfilesample == 1){
        snprintf(READ_ID,512,"T%d_RID%zu_S%d_%s:%d-%d_length:%d_mod%d%d%d", struct_obj->threadno, rid,strandR1,
          struct_obj->reffasta->BedReferenceEntries[chr_idx].chromosome,
          struct_obj->reffasta->BedReferenceEntries[chr_idx].start+posB,
          struct_obj->reffasta->BedReferenceEntries[chr_idx].start+posE-1,
          fraglength,ReadDeam,FragMisMatch,has_indels);        
      }
      else{
        // -circ: a fragment across the end of the chromosome ends at a position from its start, so the
        // end is below the start (e.g. chr:1979-278 on a chromosome of 2000); it used to be past the end
        int name_end = (struct_obj->simmode == 1 && (size_t)posE > chr_end) ? (int)(posE-chr_end) : posE;
        snprintf(READ_ID,512,"T%d_RID%zu_S%d_%s:%d-%d_length:%d_mod%d%d%d", struct_obj->threadno, rid,strandR1,chr,posB+1,name_end,fraglength,ReadDeam,FragMisMatch,has_indels);
      }
      
      int nsofts[2] = {0,0}; //this will contain the softclip information to be used by sam/bam/cram output format for adapter and polytail
      //below will contain the number of bases for R1 and R2 that should align to reference before adding adapters and polytail
      int naligned[2] = {(int)strlen(seq_r1),-1};
      if(PE==struct_obj->SeqType)
        naligned[1] = strlen(seq_r2);
      
      //add adapters
      if(struct_obj->AddAdapt){
        //Because i have reverse complemented the correct sequences and adapters depending on the strand origin (or flags), i know all adapters will be in 3' end
        nsofts[0] = std::min(struct_obj->maxreadlength-strlen(seq_r1),std::string(struct_obj->Adapter_1).length());
        strncpy(seq_r1+strlen(seq_r1),struct_obj->Adapter_1,nsofts[0]);

        if(PE==struct_obj->SeqType){
          nsofts[1] = std::min(struct_obj->maxreadlength-strlen(seq_r2),std::string(struct_obj->Adapter_2).length());
          strncpy(seq_r2+strlen(seq_r2),struct_obj->Adapter_2,nsofts[1]);
        }
      }

      //add polytail, like Poly-G appended after the adapater if sequence+adapter is below sequencing cycle length
      if (struct_obj->PolyNt != 'F') {
        int nitems = struct_obj->maxreadlength-strlen(seq_r1);
        memset(seq_r1+strlen(seq_r1),struct_obj->PolyNt,nitems);
        nsofts[0] += nitems;
        if(PE==struct_obj->SeqType){
          nitems = struct_obj->maxreadlength-strlen(seq_r2);
          memset(seq_r2+strlen(seq_r2),struct_obj->PolyNt,nitems);
          nsofts[1] += nitems;
        }
      }

      if(struct_obj->SAMout){
        if((int)strlen(seq_r1)!=(naligned[0]+nsofts[0])){
          fprintf(stderr,"Number of aligned bases + number of adap + poly does not match\n");
          exit(1);
        }
        //below only runs for PE that is when nalign[1] is not -1
        if(naligned[1]!=-1 && (int)strlen(seq_r2)!=naligned[1]+nsofts[1]){
          fprintf(stderr,"Number of aligned bases + number of adap + poly does not match\n");
          exit(1);
        }
      }

      //now seq_r1 and seq_r2 is completely done, we can generate the quality score if the format is different for Fasta
      if (struct_obj->OutputFormat==faT ||struct_obj->OutputFormat==fagzT){
        // the sequencing error flag and the duplicate number, in the name so PCR duplicates (-dup) differ
        snprintf(READ_ID+strlen(READ_ID),512-strlen(READ_ID),"%d_F%d",0,FragNo);
        ksprintf(fqs[0],">%s R1\n%s\n",READ_ID,seq_r1);//make this into read
        if (PE==struct_obj->SeqType)
        ksprintf(fqs[1],">%s R2\n%s\n",READ_ID,seq_r2);
      } 
      else{
        //Fastq and Sam needs quality scores
        // has_seqerr is 1 if either read of a pair got a sequencing error (it used to be read 2's alone);
        // the reads are never longer than the cycles of the profile, which is checked at the start
        if(struct_obj->FixedQual_r1r2 > 0){
          has_seqerr = sample_fixed_quality(seq_r1,qual_r1,struct_obj->FixedQual_r1r2,strlen(seq_r1),rand_alloc,struct_obj->DoSeqErr,ErrProbTypeOffset);
          if (PE==struct_obj->SeqType)
            has_seqerr |= sample_fixed_quality(seq_r2,qual_r2,struct_obj->FixedQual_r1r2,strlen(seq_r2),rand_alloc,struct_obj->DoSeqErr,ErrProbTypeOffset);
        }
        else{
          has_seqerr = sample_qualities(seq_r1,qual_r1,strlen(seq_r1),struct_obj->qual_r1,rand_alloc,struct_obj->DoSeqErr);
          if (PE==struct_obj->SeqType)
            has_seqerr |= sample_qualities(seq_r2,qual_r2,strlen(seq_r2),struct_obj->qual_r2,rand_alloc,struct_obj->DoSeqErr);
        }
        // the sequencing error flag and the duplicate number, in the name so PCR duplicates (-dup) differ
        snprintf(READ_ID+strlen(READ_ID),512-strlen(READ_ID),"%d_F%d",has_seqerr,FragNo);

        //write fq if requested
        if (struct_obj->OutputFormat==fqT || struct_obj->OutputFormat==fqgzT){
          ksprintf(fqs[0],"@%s R1\n%s\n+\n%s\n",READ_ID,seq_r1,qual_r1);
          if (PE==struct_obj->SeqType)
            ksprintf(fqs[1],"@%s R2\n%s\n+\n%s\n",READ_ID,seq_r2,qual_r2);
        }

        //If Sequence Alignment/Map format is desired all sequencing reads needs to be reverted back to reference orientation (+ strand)
        if(struct_obj->SAMout){
          // generate CIGAR string with different operations
          // CIGAR of each read: the aligned bases, then the adapter and poly-G bases as a soft clip at
          // the 3' end of the read (the start of the record for a read on the reverse strand). With
          // indels the aligned part comes from the columns of the fragment: a forward read has the
          // first bases of the fragment (in reference orientation), a reverse read the last.
          std::vector<uint32_t> AlignCigar[2];
          bool unmapped[2] = {false,false};
          hts_pos_t ref_offset[2] = {0,0}; // reference bases before the first aligned base, from the fragment start

          if (struct_obj->Align){
            for(int r=0;r<(PE==struct_obj->SeqType ? 2 : 1);r++){
              int reverse = (SamFlags[r] & BAM_FREVERSE) != 0;
              if(IndelCols.l > 0)
                cigar_from_columns(IndelCols.s,IndelCols.l,reverse ? fragmentLength-naligned[r] : 0,naligned[r],AlignCigar[r],&ref_offset[r]);
              else
                AlignCigar[r].push_back(bam_cigar_gen(naligned[r],BAM_CMATCH));
              if(nsofts[r] > 0){
                uint32_t clip = bam_cigar_gen(nsofts[r],BAM_CSOFT_CLIP);
                if(reverse && bam_cigar_op(AlignCigar[r].front()) == BAM_CSOFT_CLIP)
                  AlignCigar[r].front() = bam_cigar_gen(bam_cigar_oplen(AlignCigar[r].front())+nsofts[r],BAM_CSOFT_CLIP);
                else if(!reverse && bam_cigar_op(AlignCigar[r].back()) == BAM_CSOFT_CLIP)
                  AlignCigar[r].back() = bam_cigar_gen(bam_cigar_oplen(AlignCigar[r].back())+nsofts[r],BAM_CSOFT_CLIP);
                else if(reverse)
                  AlignCigar[r].insert(AlignCigar[r].begin(),clip);
                else
                  AlignCigar[r].push_back(clip);
              }
              // clip_cigar_ends coalesces an insertion-only read into one soft clip.
              // Keep its sequence and qualities in sequencing orientation.
              unmapped[r] = AlignCigar[r].size()==1 && bam_cigar_op(AlignCigar[r][0])==BAM_CSOFT_CLIP;
            }
            if(!unmapped[0] && (SamFlags[0] & BAM_FREVERSE)){
              // change reads orientation
              ReversComplement(seq_r1);
              reverseChar(qual_r1,strlen(seq_r1));
            }
            if (PE==struct_obj->SeqType && !unmapped[1] && (SamFlags[1] & BAM_FREVERSE)){
              ReversComplement(seq_r2);
              reverseChar(qual_r2,strlen(seq_r2));
            }
          }
          //now reads, cigards and quals are correct 

          //generating sam field information - id, position etc. 
          size_t l_aux = 2; uint8_t mapq = 60;
          hts_pos_t min_beg = posB;
          hts_pos_t max_end = posE;
          hts_pos_t insert = max_end - min_beg;
          hts_pos_t mpos;

          // the QNAME is the read name without " R1"/" R2": the SAM format allows no spaces in it,
          // the mates of a pair must have the same QNAME, and the FLAG says which is read 1 and 2
          int insert_mate = 0; //TLEN
          int chr_idx_read = -1;
          if(PE==struct_obj->SeqType){
            if (struct_obj->Align != 0){
              chr_idx_read = chr_idx;
              insert_mate = insert;
            }        
          }
          /*
          https://github.com/samtools/htslib/blob/develop/htslib/sam.h#L1040C1-L1047C1
          int bam_set1(bam1_t *bam,
            size_t l_qname, const char *qname,
            uint16_t flag, int32_t tid, hts_pos_t pos, uint8_t mapq,
            size_t n_cigar, const uint32_t *cigar,
            int32_t mtid, hts_pos_t mpos, hts_pos_t isize,
            size_t l_seq, const char *seq, const char *qual,
            size_t l_aux);
          */

          if (!struct_obj->Align || (unmapped[0] && (SE==struct_obj->SeqType || unmapped[1]))){
            // Preserve MAPQ 255 for explicit -na, use 0 for reads with no alignment.
            mapq = struct_obj->Align ? 0 : 255;
            // Unplaced records, with the reads as sequenced. Read 1 and 2 of a pair are flagged
            // 77 (paired, unmapped, mate unmapped, first) and 141 (... last); RNAME, RNEXT and
            // CIGAR are '*', and POS, PNEXT and TLEN are 0, as the SAM format has it for unmapped reads
            bam_set1_or_die(struct_obj->list_of_reads[struct_obj->LengthData++],
              strlen(READ_ID),READ_ID,
              (PE==struct_obj->SeqType) ? (BAM_FPAIRED|BAM_FUNMAP|BAM_FMUNMAP|BAM_FREAD1) : BAM_FUNMAP,
              -1,-1,mapq,0,NULL,-1,-1,0,
              strlen(seq_r1),seq_r1,qual_r1,l_aux);
            if (PE==struct_obj->SeqType)
              bam_set1_or_die(struct_obj->list_of_reads[struct_obj->LengthData++],
                strlen(READ_ID),READ_ID,BAM_FPAIRED|BAM_FUNMAP|BAM_FMUNMAP|BAM_FREAD2,
                -1,-1,mapq,0,NULL,-1,-1,0,
                strlen(seq_r2),seq_r2,qual_r2,l_aux);
          }

          else{
            // a read on the reverse strand ends where the fragment ends; one on the forward strand
            // starts where it starts. naligned leaves out the adapter and poly-G bases (soft clipped)
            hts_pos_t pos[2];
            for(int r=0;r<2;r++){
              if(IndelCols.l > 0)
                pos[r] = min_beg+ref_offset[r]; // the CIGAR has the indels, so the read starts at its first aligned base
              else
                pos[r] = (SamFlags[r] & BAM_FREVERSE) ? max_end-naligned[r] : min_beg;
              if(pos[r] < 0) pos[r] = 0;
            }
            if(unmapped[0] || unmapped[1]){
              // One unmapped mate: place it at the mapped mate's position for sorting.
              // Neither record has a template span or belongs to a proper pair.
              int u = unmapped[0] ? 0 : 1;
              int m = 1-u;
              SamFlags[u] = (SamFlags[u] | BAM_FUNMAP) & ~(BAM_FPROPER_PAIR | BAM_FREVERSE);
              SamFlags[m] = (SamFlags[m] | BAM_FMUNMAP) & ~(BAM_FPROPER_PAIR | BAM_FMREVERSE);
              pos[u] = pos[m];
              AlignCigar[u].clear();
              insert_mate = 0;
            }
            else if(IndelCols.l > 0 && PE==struct_obj->SeqType){
              // the template runs from the leftmost aligned base to the rightmost one of the pair
              hts_pos_t end0 = pos[0]+bam_cigar2rlen(AlignCigar[0].size(),AlignCigar[0].data());
              hts_pos_t end1 = pos[1]+bam_cigar2rlen(AlignCigar[1].size(),AlignCigar[1].data());
              insert_mate = std::max(end0,end1)-std::min(pos[0],pos[1]);
            }
            if(struct_obj->simmode == 1){
              // -circ: a read starting past the end of the chromosome starts that far from its start,
              // as POS and PNEXT must be from 1 to LN. A read across the end keeps its POS and runs past
              // LN, which TP:circular allows. TLEN stays the length of the template
              for(int r=0;r<2;r++)
                if(pos[r] >= (hts_pos_t)chr_end)
                  pos[r] -= chr_end;
            }
            if (SE==struct_obj->SeqType){
              mpos = -1;
              bam_set1_or_die(struct_obj->list_of_reads[struct_obj->LengthData++],
                strlen(READ_ID),READ_ID,
                SamFlags[0],chr_idx,pos[0],mapq,
                AlignCigar[0].size(),AlignCigar[0].data(),
                chr_idx_read,mpos,insert_mate,
                strlen(seq_r1),seq_r1,qual_r1,
                l_aux);
            }
            else if (PE==struct_obj->SeqType){
              // TLEN is positive for the leftmost read of the pair, the forward one
              hts_pos_t tlen1 = (SamFlags[0] & BAM_FREVERSE) ? -insert_mate : insert_mate;
              bam_set1_or_die(struct_obj->list_of_reads[struct_obj->LengthData++],
                strlen(READ_ID),READ_ID,
                SamFlags[0],chr_idx,pos[0],unmapped[0] ? 0 : mapq,
                AlignCigar[0].size(),AlignCigar[0].data(),
                chr_idx_read,pos[1],tlen1,
                strlen(seq_r1),seq_r1,qual_r1,
                l_aux);
              bam_set1_or_die(struct_obj->list_of_reads[struct_obj->LengthData++],
                strlen(READ_ID),READ_ID,
                SamFlags[1],chr_idx,pos[1],unmapped[1] ? 0 : mapq,
                AlignCigar[1].size(),AlignCigar[1].data(),
                chr_idx_read,pos[0],-tlen1,
                strlen(seq_r2),seq_r2,qual_r2,l_aux);
            }
          }
        
          if (struct_obj->LengthData < struct_obj->MaximumLength){   
            // write the simulated sequencing reads to sam format
            pthread_mutex_lock(&write_mutex);
            for (int k = 0; k < struct_obj->LengthData; k++){
              write_sam_or_die(struct_obj->SAMout,struct_obj->SAMHeader,struct_obj->list_of_reads[k]);
            }
            pthread_mutex_unlock(&write_mutex);
            struct_obj->LengthData = 0;
          }
          fqs[0]->l = fqs[1]->l = 0;
        }
      }
      
      // store sequencing reads and indel information to internal stochastic indel file
      if (struct_obj->DoIndel && struct_obj->IndelDumpFile != NULL){
        ksprintf(indel,"%s\t%s\n",READ_ID,IndelDump.info.s);

        if (struct_obj->bgzf_fp[2]){
          if (indel->l > 0){
            pthread_mutex_lock(&write_mutex);
            write_bgzf_or_die(struct_obj->bgzf_fp[2],indel->s,indel->l);
            pthread_mutex_unlock(&write_mutex);
            indel->l = 0;
          }
        }
      }

      // write simulated sequencing reads to output file 
      if (struct_obj->bgzf_fp[0]){
        if (fqs[0]->l > BufferLength){
          pthread_mutex_lock(&write_mutex);
          write_bgzf_or_die(struct_obj->bgzf_fp[0],fqs[0]->s,fqs[0]->l);
          if (PE==struct_obj->SeqType){
            write_bgzf_or_die(struct_obj->bgzf_fp[1],fqs[1]->s,fqs[1]->l);
          }
          pthread_mutex_unlock(&write_mutex);
          fqs[0]->l = fqs[1]->l = 0;
        }
      }

      // reset sequencing reads and quality strings
      memset(qual_r1, 0, ReadCap); 
      memset(qual_r2, 0, ReadCap);
      memset(seq_r1, 0, ReadCap);
      memset(seq_r2, 0, ReadCap);

      // increment simulate read count
      localread++;
      current_reads_atom++;
      //printing out the number of simulated reads depending on the modulo value
      if (current_reads_atom > 1 && current_reads_atom%moduloread == 0)
        fprintf(stderr,"\t-> Thread %d produced %zu reads with a current total of %zu\n",struct_obj->threadno,moduloread,current_reads_atom);
    }
    chr_idx = -1;
  }

  // save the remaining reads
  if (struct_obj->bgzf_fp[0]){
    if (fqs[0]->l > 0){
      pthread_mutex_lock(&write_mutex);
      write_bgzf_or_die(struct_obj->bgzf_fp[0],fqs[0]->s,fqs[0]->l);
      if (PE==struct_obj->SeqType){
        write_bgzf_or_die(struct_obj->bgzf_fp[1],fqs[1]->s,fqs[1]->l);
      }
      pthread_mutex_unlock(&write_mutex);
	    fqs[0]->l = fqs[1]->l = 0;
    } 
  }

  if (struct_obj->bgzf_fp[2]){
    if (indel->l > 0){
      pthread_mutex_lock(&write_mutex);
      write_bgzf_or_die(struct_obj->bgzf_fp[0],indel->s,indel->l);
      pthread_mutex_unlock(&write_mutex);
	    indel->l = 0;
    } 
  }

  fprintf(stderr,"\t-> Fragments or reads skipped due to 'N' %d \n",sampled_skipped);

  // free all memory for created sequences
  for(int j=0; j<struct_obj->MaximumLength;j++){
    bam_destroy1(struct_obj->list_of_reads[j]);
  }
  
  fraglen_destroy(sf);

  if(fqs[0]->s)
    free(fqs[0]->s);
  if(fqs[1]->s)
    free(fqs[1]->s);

  free(fqs[0]);
  free(fqs[1]);
  
  free(indel->s);
  free(indel);
  indel_dump_free(&IndelDump);
  free(IndelCols.s);

  mrand_destroy(rand_alloc);
  
  fprintf(stderr,"\t-> Number of reads generated by thread %d is %zu \n",struct_obj->threadno,localread);

  free(FragmentSequence);
  free(seq_r1); free(seq_r2); free(qual_r1); free(qual_r2);
  for(int i=0;i<4;i++)
    free(BriggsBuf[i]);
  if(struct_obj->totalThreads>1)
    pthread_exit(NULL);
  
  return 0;
}
