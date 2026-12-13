#include <zlib.h>
#include <cstring>
#include <cassert>
#include <cmath>
#include <htslib/kstring.h>

#include "sample_qscores.h"
#include "mrand.h"
#include "NGSNGS_misc.h"

#define LENS 10000
#define MAXBINS 100

extern int refToInt[256];
extern char intToRef[4];

// Phred score to error probability, 10^(-q/10). Filled once before main() and only read
// afterwards, so the sampling threads can share it.
double phred2Prob[256];

static struct Phred2ProbInit{
  Phred2ProbInit(){
    for(int qscore=0;qscore<256;qscore++)
      phred2Prob[qscore] = pow(10,(-(double)qscore)/10);
  }
} phred2prob_init;

quality_profile_t *quality_profile_load(const char *freqfile,int ntcharoffset){
  /*
  quality_profile_load - reads a nucleotide quality profile and sets up an alias sampler of the qualities
  for each base and cycle.

  @param freqfile     the profile (.txt or .txt.gz)
  @param ntcharoffset added to the qualities: 33 for fastq, 0 for sam/bam/cram
  @return             the profile; free it with quality_profile_free
  */
  quality_profile_t *q = new quality_profile_t();
  q->offset = ntcharoffset;
  char *ntqual = q->nt_qual;
  double *ErrProb = q->err;

  // the samplers of each base and cycle
  alias_sampler_t ***dists = new alias_sampler_t**[5];

  // Read lines from the file and store them in the vector

  std::vector<char *> all_lines;
  gzFile gz = gzopen(freqfile,"rb");
  if(gz == Z_NULL){
    fprintf(stderr,"\t-> Could not open the quality profile '%s'\n",freqfile);
    exit(1);
  }
  char buf[LENS];
  while(gzgets(gz,buf,LENS))
    all_lines.push_back(strdup(buf));
  gzclose(gz);

  // 2 lines, then 5 blocks of one line per cycle; every line must have its numbers (an empty line
  // used to crash: strtok gave NULL to atof)
  if(all_lines.size() < 7 || (all_lines.size()-2) % 5 != 0)
    die("The quality profile '%s' has %zu lines, but it must have 2 + 5 x (number of cycles)",freqfile,all_lines.size());
  int inferredreadcycle = (all_lines.size()-2)/5; // the number of cycles

  // the numbers of line lineno (from 1), or an error naming the line
  double vals[MAXBINS];
  auto read_line = [&](int lineno,const char *what)->int{
    int n = 0;
    for(char *tok = strtok(all_lines[lineno-1],"\r\n\t "); tok != NULL; tok = strtok(NULL,"\r\n\t ")){
      char *end = NULL;
      double v = strtod(tok,&end);
      if(end == tok || *end != '\0' || !std::isfinite(v))
        die("Line %d of the quality profile '%s': '%s' is not a number (%s)",lineno,freqfile,tok,what);
      if(n >= MAXBINS)
        die("Line %d of the quality profile '%s' has more than %d numbers",lineno,freqfile,MAXBINS);
      vals[n++] = v;
    }
    if(n == 0)
      die("Line %d of the quality profile '%s' is empty; it must have %s",lineno,freqfile,what);
    return n;
  };

  // line 1: the qualities. fastq and sam hold 0 to 93 (characters 33 to 126): 94 used to be written
  // as character 127
  int nbins = read_line(1,"the qualities");
  if(nbins > QUALITY_PROFILE_MAXBINS)
    die("The quality profile '%s' has more than %d qualities",freqfile,QUALITY_PROFILE_MAXBINS);
  for(int i=0;i<nbins;i++){
    if(vals[i] != (int) vals[i] || vals[i] < 0 || vals[i] > 93)
      die("Line 1 of the quality profile '%s': the qualities must be integers from 0 to 93, the range of fastq and sam, not %g",freqfile,vals[i]);
    ntqual[i] = (char) ((int) vals[i] + ntcharoffset);
  }

  // line 2: the error probability of each quality
  if(read_line(2,"the error probabilities") != nbins)
    die("The quality profile '%s' has %d qualities on line 1 but a different number of error probabilities on line 2",freqfile,nbins);
  for(int i=0;i<nbins;i++){
    if(vals[i] < 0 || vals[i] > 1)
      die("Line 2 of the quality profile '%s': the error probabilities must be from 0 to 1, not %g",freqfile,vals[i]);
    ErrProb[i] = vals[i];
  }

  // The blocks in the file are A, T, G, C, N; the samplers index them with refToInt (A, C, G, T, N)
  const char block_bases[5] = {'A','T','G','C','N'};
  for(int b=0;b<5;b++){
    int d = refToInt[(int)block_bases[b]];
    dists[d] = new alias_sampler_t *[inferredreadcycle];

    for(int pos = 0 ; pos<inferredreadcycle;pos++){
      int lineno = 3+b*inferredreadcycle+pos;
      int at = read_line(lineno,"the cumulative probabilities of the qualities");
      if(at != nbins)
        die("Line %d of the quality profile '%s' has %d numbers, but there are %d qualities on line 1",lineno,freqfile,at,nbins);

      // The line is cumulative: column i is P(quality <= score i), so it never decreases (a decreasing
      // line used to be accepted); after 1 the remaining columns may be 0. The sampler needs the
      // probability of each score: the difference to the previous.
      double probs[MAXBINS];
      double prev = 0;
      for(int i=0;i<nbins;i++){
        double v = vals[i];
        if(v < 0 || v > 1.000001)
          die("Line %d of the quality profile '%s': the cumulative probabilities must be from 0 to 1, not %g",lineno,freqfile,v);
        if(v < prev - 1e-9 && !(prev >= 0.999 && v == 0))
          die("Line %d of the quality profile '%s' decreases (%g after %g); the lines must be cumulative",lineno,freqfile,v,prev);
        double cum = v > prev ? v : prev;
        probs[i] = cum - prev;
        prev = cum;
      }
      if(prev < 0.999)
        die("Line %d of the quality profile '%s' does not reach 1; the lines must be cumulative",lineno,freqfile);

      dists[d][pos] = alias_sampler_alloc(probs,nbins);
    }
  }

  // Free the memory allocated by strdup for each line
  for (unsigned long i = 0; i < all_lines.size(); i++){
    free(all_lines[i]);
  }

  q->dist = dists;
  q->cycles = inferredreadcycle;
  return q;
}

void quality_profile_free(quality_profile_t *q){
  if(q == NULL)
    return;
  for(int base=0;base<5;base++){
    for(int pos=0;pos<q->cycles;pos++)
      alias_sampler_free(q->dist[base][pos]);
    delete[] q->dist[base];
  }
  delete[] q->dist;
  delete q;
}

// a sequencing error: the base becomes one of the other three (any of the four for N), with the
// random numbers drawn as they always were
static void sequencing_error(char *base,int inbase,mrand_t *mr){
  int outbase;
  while ((outbase=(int)floor(4*mrand_pop(mr))) == inbase){}
  *base = intToRef[outbase];
}

int sample_qualities(char *bases,char *quals,int len,const quality_profile_t *q,mrand_t *mr,int sim_error){
  /*
  sample_qualities - draws a quality score for each base from a quality profile (-q, -q1, -q2), by base
  and position, and with sim_error turns a base into a sequencing error with the error probability of
  its quality (line 2 of the profile).

  @param bases     the read, changed in place by sequencing errors
  @param quals     where the qualities are written (len characters, with the offset of the profile added)
  @param q         the profile, from quality_profile_load; a read longer than its cycles is an error
  @return          1 if a sequencing error was made, else 0
  */
  if(len > q->cycles)
    die("A read of %d bases is longer than the %d cycles of the quality profile",len,q->cycles);
  int seq_err = 0;
  for(int i=0;i<len;i++){
    double dtemp1 = mrand_pop(mr);
    double dtemp2 = mrand_pop(mr);
    int inbase = refToInt[(unsigned char)bases[i]];
    int col = alias_sampler_draw(q->dist[inbase][i],dtemp1,dtemp2);
    quals[i] = q->nt_qual[col];
    // the error probability of the quality is that of line 2 of the profile, as the README has it: it
    // used to be read and checked but not used (10^(-Q/10) instead)
    if(sim_error && mrand_pop(mr) < q->err[col]){
      sequencing_error(&bases[i],inbase,mr);
      seq_err = 1;
    }
  }
  return seq_err;
}

int sample_fixed_quality(char *bases,char *quals,int qual,int len,mrand_t *mr,int sim_error,int offset){
  /*
  sample_fixed_quality - gives every base the quality qual (-qs), and with sim_error turns a base into a
  sequencing error with the error probability of that quality.

  @param quals  where the qualities are written (qual+offset), or NULL
  @return       1 if a sequencing error was made, else 0
  */
  int seq_err = 0;
  double perr = phred2Prob[qual];
  for(int i=0;i<len;i++){
    if(quals)
      quals[i] = (char)(qual+offset);
    if(sim_error && mrand_pop(mr) < perr){
      sequencing_error(&bases[i],refToInt[(unsigned char)bases[i]],mr);
      seq_err = 1;
    }
  }
  return seq_err;
}

#ifdef __WITH_MAIN__
int main(int argc, char **argv){
  const char *profile_fname = "data/quality/acc_freq_l150_r1.txt.gz";
  char ntquals[1024];
  double errorArray[1024];
  int maxreadcycles = 150;
  mrand_t *mr = mrand_alloc(3,88);
  char bases[30];
  char qscores[30];
  memset(bases,'\0',30);
  memset(qscores,'\0',30);

  char specific_char = 'I';
  char* char_array = (char*)malloc((30 + 1) * sizeof(char));
  for(int i=0;i<30;i++){
    bases[i] = intToRef[(int)floor(drand48()*4)];
    char_array[i] = specific_char;
    std::cout << " i " << i << " bases " << bases[i] << std::endl;
  }
  sample_fixed_quality(bases,qscores,10,30,mr,1,33);
  fprintf(stderr,"@readname\n%s\n+\n%s\n",bases,qscores);
  //gtggTAGAGATAAAGCACATTCTTTAGGAGTGAATATGGNNTNNCTGCNCGCANANTGNNATTGNNTTGCNNNTNNANCGNNNCNNTNNNGNTTNGCNACAGCNANGNNA
  return 0;
}
#endif

//g++ sample_qscores.cpp alias_sampler.o mrand.o NGSNGS_misc.o -std=c++11 -lm -lz -D__WITH_MAIN__ -o Scores