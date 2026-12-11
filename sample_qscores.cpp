#include <zlib.h>
#include <cstring>
#include <cassert>
#include <htslib/kstring.h>

#include "RandSampling.h"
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

ransampl_ws ***ReadQuality(char *ntqual, double *ErrProb, int ntcharoffset,const char *freqfile,int &inferredreadcycle){
  /*
  ReadQuality - reads quality scores and error probabilities from the input frequency file and sets up alias sampling distributions for cycle specific sequencing error depending on nucleotide
 
  @param ntqual            A character array where nucleotide quality scores will be stored.
  @param ErrProb           An array where error probabilities corresponding to each read position will be stored.
  @param ntcharoffset      An integer offset to adjust quality scores.
  @param freqfile          Path to the input frequency file containing quality score data.
  @param inferredreadcycle Reference to an integer where the inferred read cycle count will be stored.
  
  @return                  A 3D array of pointers (`ransampl_ws ***`) representing the alias method 
                           workspaces set up for each of the 5 bins representing possible nucleotide substitution errors (A,G,C,T,N) given read positions.
  */

  // Allocate memory for the 3D array of distribution
  ransampl_ws ***dists = new ransampl_ws**[5];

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

  inferredreadcycle = (all_lines.size()-2)/5; // Infer the number of sequencing cycles from the input data

  // Loop over each of the 5 bins
  int nbins = -1;
  double probs[MAXBINS];

  // The blocks in the file are A, T, G, C, N; the samplers index them with refToInt (A, C, G, T, N)
  const char block_bases[5] = {'A','T','G','C','N'};
  for(int b=0;b<5;b++){
    int d = refToInt[(int)block_bases[b]];
    dists[d] = new ransampl_ws *[inferredreadcycle];

    // Loop over each read position
    for(int pos = 0 ; pos<inferredreadcycle;pos++){
      int at = 0;
      probs[at++] = atof(strtok(all_lines[2+b*inferredreadcycle+pos],"\n\t "));
      char *tok = NULL;

      // Parse probabilities from the line
      while(((tok=strtok(NULL,"\n\t ")))){
	      probs[at++] = atof(tok);
	      assert(at<MAXBINS);
      }

      // Validate that all bins have the same number of columns (the substitutions)
      if(nbins==-1){
	      nbins = at;
      }
      if(nbins!=at){
	      fprintf(stderr,"Problems, number of columns is different nbins: %d at: %d\n",nbins,at);
	      exit(1);
      }

      // The line is cumulative: column i is P(quality <= score i); after 1 the remaining columns
      // are 0. ransampl_set needs the probability of each score: the difference to the previous.
      double prev = 0;
      for(int i=0;i<nbins;i++){
        double cum = probs[i] > prev ? probs[i] : prev;
        probs[i] = cum - prev;
        prev = cum;
      }
      if(prev < 0.999)
        die("Line %d of the quality profile '%s' does not reach 1; the lines must be cumulative",3+b*inferredreadcycle+pos,freqfile);

      // Allocate and set up the alias method for the current position
      dists[d][pos] =  ransampl_alloc( nbins );
      ransampl_set(dists[d][pos],probs);
    }
  }

  // Parse the nucleotide quality scores from the first line
  int qualidx = 1;
  ntqual[0] = (char) (atoi(strtok(all_lines[0],"\n\t "))+ntcharoffset);
  char *qualtok = NULL;
  while(((qualtok=strtok(NULL,"\n\t ")))){
    ntqual[qualidx++] = (char) (atoi(qualtok)+ntcharoffset);
  }
  int Err_idx = 1;

  // Parse the error probabilities from the second line
  ErrProb[0] = atof(strtok(all_lines[1],"\n\t"));
  char *Errtok = NULL;
  while ((Errtok=strtok (NULL,"\n\t"))){
    ErrProb[Err_idx++] = (double) atof(Errtok);
  }

  // Free the memory allocated by strdup for each line
  for (unsigned long i = 0; i < all_lines.size(); i++){
    free(all_lines[i]);
  }
  
  return dists;
}

// a sequencing error: the base becomes one of the other three (any of the four for N), with the
// random numbers drawn as they always were
static void sequencing_error(char *base,int inbase,mrand_t *mr){
  int outbase;
  while ((outbase=(int)floor(4*mrand_pop(mr))) == inbase){}
  *base = intToRef[outbase];
}

int sample_qualities(char *bases,char *quals,int len,ransampl_ws ***ws,int ncycles,const char *nt_quals,
                     mrand_t *mr,int sim_error,int offset){
  /*
  sample_qualities - draws a quality score for each base from a quality profile (-q, -q1, -q2), by base
  and position, and with sim_error turns a base into a sequencing error with the error probability of
  its quality.

  @param bases     the read, changed in place by sequencing errors
  @param quals     where the qualities are written (len characters, with offset added)
  @param ws        the samplers of the profile, ws[base][position], from ReadQuality
  @param ncycles   the number of positions of the profile; a longer read is an error
  @param nt_quals  the quality of each column of the profile, with offset added
  @return          1 if a sequencing error was made, else 0
  */
  if(len > ncycles)
    die("A read of %d bases is longer than the %d cycles of the quality profile",len,ncycles);
  int seq_err = 0;
  for(int i=0;i<len;i++){
    double dtemp1 = mrand_pop(mr);
    double dtemp2 = mrand_pop(mr);
    int inbase = refToInt[(unsigned char)bases[i]];
    quals[i] = nt_quals[ransampl_draw2(ws[inbase][i],dtemp1,dtemp2)];
    if(sim_error && mrand_pop(mr) < phred2Prob[(unsigned char)quals[i]-offset]){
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
  //ransampl_ws ***ws = ReadQuality(ntquals,errorArray,33,profile_fname);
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

//g++ sample_qscores.cpp RandSampling.o mrand.o NGSNGS_misc.o -std=c++11 -lm -lz -D__WITH_MAIN__ -o Scores