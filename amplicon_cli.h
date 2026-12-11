#ifndef AMPLICONCLI_H
#define AMPLICONCLI_H
#include <cstdlib>
#include <ctime>
#include <cstring>
#include <cstdio>
#include <cstdint>

enum ampliconformat_e {unknownT, faT, fagzT, fqT, fqgzT, samT, bamT};

// Define parameters
typedef struct{
  const char* Amplicon_in_pars;
  const char* Amplicon_out_pars;
  char *BriggsBiotin;  //the four briggs parameters of -m
  int BriggsIllumina;  //1 for -m Illumina (SimBriggsModel2), 0 for -m Roche454 (briggs_biotin)
  char *Indel;         //the four indel parameters in relation to random indels
  int Threads;
  int64_t Seed;               //the seed of -s (SeedArg) times 1000
  int64_t SeedArg;            //the value of -s, or the one drawn from the time and the PID if -s is not given
  int SeedGiven;              //1 if the seed was given with -s, 0 if it was drawn
  char *SubProfile;           //filename for misincorperation, typespecific and position specific
  int rng_type;
  int fixqual;
  int DoSeqErr;
  char *QualProfile; 
  ampliconformat_e OutFormat ;  //fq, fq.gz, fa, fa.gz, sam, bam, cram
  char *CommandRun;           //actual command run in same order

}argStruct;

argStruct *amplicongetpars(int argc,char ** argv);

int amplicon_help_page(FILE *fp);
void amplicongetpars_destroy(argStruct *mypars);

#endif
