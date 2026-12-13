#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm> //std::reverse
#include <iostream>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include <htslib/bgzf.h>
#include <htslib/kstring.h>
#include <zlib.h>
#include <errno.h>
#include <stdint.h>
#include <random>

#include <pthread.h>

typedef struct{
  const char *MapDMG_mis_in;
  const char *NGSNGS_mis_out;
}argStruct;

int help_page(FILE *fp){
  fprintf(fp,"Misincorporation converter - converting MapDamage 2.0 misincorporation files into NGSNGS misincorporation format\n");
  fprintf(fp,"Creates a global genome misincorporation file - not chromosome specific.\n\n");
  fprintf(fp,"Usage\n./MisConvert -i <MapDamage Misincorporation file> -o <NGSNGS misincorporation file>\n");
  fprintf(fp,"\nExample\n./MisConvert -i misincorporation.txt -o NGSNGS_mis.txt\n");
  fprintf(fp,"./MisConvert --input misincorporation.txt --output NGSNGS_mis.txt\n");
  fprintf(fp,"\nOptions: \n");
  fprintf(fp,"-h | --help: \t Print help page.\n");
  fprintf(fp,"-v | --version:  Print version.\n\n");
  fprintf(fp,"-i | --input: \t MapDamage misincorporation input file in .txt or .txt.gz format.\n");
  fprintf(fp,"-o | --output: \t NGSNGS misincorporation output file in .txt format.\n");
  exit(1);
  return 0;
}

argStruct *getpars(int /*argc*/,char ** argv){
  argStruct *mypars = new argStruct;
  mypars->MapDMG_mis_in = NULL;
  mypars->NGSNGS_mis_out = NULL;
  ++argv;
  while(*argv){
    //fprintf(stderr,"ARGV %s\n",*argv);
    if(strcasecmp("-i",*argv)==0 || strcasecmp("--input",*argv)==0){
      mypars->MapDMG_mis_in = strdup(*(++argv));
    }
    else if(strcasecmp("-o",*argv)==0 || strcasecmp("--output",*argv)==0){
      mypars->NGSNGS_mis_out = strdup(*(++argv));
    }
    else{
      fprintf(stderr,"unrecognized input option %s, see NGSNGS help page\n\n",*(argv));
      exit(1);
    }
    ++argv;
  }
  return mypars;
}


/*
  The -mf file of NGSNGS (see mismatch_profile.cpp mismatch_profile_apply and the README) has 8 blocks of N lines:
  5' end for reference A, T, G and C (positions 1..N from the 5' end), then the 3' end for A, T, G
  and C (positions 1..N from the 3' end, so the first line of a block is the last nucleotide).
  Each line has the cumulative probabilities of the nucleotide becoming A, T, G and C.

  mapDamage counts in the columns A, C, G and T every reference nucleotide at a position, and in the
  columns X>Y those of them that are read as Y, so P(X>Y) = (X>Y)/X and P(X>X) = 1 - sum of them.
  The counts are summed over chromosomes and strands.
*/
static const char *ngsngs_order = "ATGC"; // the order of the blocks and of the columns of -mf

static int base_index(char b){
  const char *p = strchr(ngsngs_order,b);
  return p ? (int)(p-ngsngs_order) : -1;
}

int main_Mis(int argc,char **argv){
  if(argc==1||(argc==2&&(strcasecmp(argv[1],"--version")==0||strcasecmp(argv[1],"-v")==0||
                          strcasecmp(argv[1],"--help")==0||strcasecmp(argv[1],"-h")==0))){
    help_page(stderr);
    return 0;
  }
  argStruct *mypars = getpars(argc,argv);
  if(mypars->MapDMG_mis_in == NULL || mypars->NGSNGS_mis_out == NULL){
    fprintf(stderr,"\t-> Provide the mapDamage misincorporation file (-i) and the output file (-o)\n");
    exit(1);
  }

  gzFile gz = gzopen(mypars->MapDMG_mis_in,"r");
  if(gz == Z_NULL){
    fprintf(stderr,"\t-> Could not open the mapDamage misincorporation file '%s'\n",mypars->MapDMG_mis_in);
    exit(1);
  }

  // counts[end][pos][from]: the reference nucleotide; subs[end][pos][from][to]: read as another
  // end 0 is 5p and 1 is 3p, pos is 1-based, from/to index ngsngs_order
  std::vector<std::vector<double> > counts[2];
  std::vector<std::vector<std::vector<double> > > subs[2];
  int npos = 0;

  // the columns of the header line: Chr End Std Pos A C G T Total G>A C>T ...
  std::vector<std::string> header;
  int col_end=-1,col_pos=-1,col_base[4]={-1,-1,-1,-1};
  int lineno = 0;
  char buf[8192];
  while(gzgets(gz,buf,sizeof(buf))){
    lineno++;
    buf[strcspn(buf,"\r\n")] = '\0';
    if(buf[0]=='#' || buf[0]=='\0')
      continue;
    std::vector<std::string> f;
    for(char *tok=strtok(buf,"\t"); tok!=NULL; tok=strtok(NULL,"\t"))
      f.push_back(tok);
    if(header.empty()){
      header = f;
      for(size_t i=0;i<header.size();i++){
        if(header[i]=="End") col_end = i;
        else if(header[i]=="Pos") col_pos = i;
        else if(header[i].size()==1 && base_index(header[i][0])>=0) col_base[base_index(header[i][0])] = i;
      }
      if(col_end<0 || col_pos<0 || col_base[0]<0 || col_base[1]<0 || col_base[2]<0 || col_base[3]<0){
        fprintf(stderr,"\t-> '%s' line %d is not a mapDamage misincorporation header (Chr End Std Pos A C G T ...)\n",mypars->MapDMG_mis_in,lineno);
        exit(1);
      }
      continue;
    }
    if(f.size() != header.size()){
      fprintf(stderr,"\t-> '%s' line %d has %zu columns, the header has %zu\n",mypars->MapDMG_mis_in,lineno,f.size(),header.size());
      exit(1);
    }
    int end;
    if(f[col_end]=="5p") end = 0;
    else if(f[col_end]=="3p") end = 1;
    else{
      fprintf(stderr,"\t-> '%s' line %d: End is '%s', not 5p or 3p\n",mypars->MapDMG_mis_in,lineno,f[col_end].c_str());
      exit(1);
    }
    int pos = atoi(f[col_pos].c_str());
    if(pos < 1){
      fprintf(stderr,"\t-> '%s' line %d: Pos is '%s', not a position from 1\n",mypars->MapDMG_mis_in,lineno,f[col_pos].c_str());
      exit(1);
    }
    if(pos > npos) npos = pos;
    for(int e=0;e<2;e++){
      while((int)counts[e].size() <= pos){
        counts[e].push_back(std::vector<double>(4,0));
        subs[e].push_back(std::vector<std::vector<double> >(4,std::vector<double>(4,0)));
      }
    }
    for(int b=0;b<4;b++)
      counts[end][pos][b] += atof(f[col_base[b]].c_str());
    // the substitution columns X>Y with X and Y nucleotides; insertions and deletions are skipped
    for(size_t i=0;i<header.size();i++){
      const std::string &h = header[i];
      if(h.size()==3 && h[1]=='>' && base_index(h[0])>=0 && base_index(h[2])>=0)
        subs[end][pos][base_index(h[0])][base_index(h[2])] += atof(f[i].c_str());
    }
  }
  gzclose(gz);
  if(npos == 0){
    fprintf(stderr,"\t-> No positions read from '%s'\n",mypars->MapDMG_mis_in);
    exit(1);
  }

  FILE *out = fopen(mypars->NGSNGS_mis_out,"w");
  if(out == NULL){
    fprintf(stderr,"\t-> Could not open the output file '%s'\n",mypars->NGSNGS_mis_out);
    exit(1);
  }
  for(int end=0;end<2;end++){
    for(int from=0;from<4;from++){
      for(int pos=1;pos<=npos;pos++){
        double n = counts[end][pos][from];
        double p[4] = {0,0,0,0};
        if(n > 0){
          double other = 0;
          for(int to=0;to<4;to++)
            if(to != from){
              p[to] = subs[end][pos][from][to]/n;
              other += p[to];
            }
          if(other > 1){
            fprintf(stderr,"\t-> %s position %d: more %c substitutions than %c in the reference\n",end==0?"5p":"3p",pos,ngsngs_order[from],ngsngs_order[from]);
            exit(1);
          }
          p[from] = 1-other;
        }
        else
          p[from] = 1; // no reference nucleotide seen: leave it unchanged
        double cum = 0;
        for(int to=0;to<4;to++){
          cum += p[to];
          fprintf(out,"%f%c",to==3 ? 1.0 : cum,to==3 ? '\n' : '\t');
        }
      }
    }
  }
  fclose(out);
  fprintf(stderr,"\t-> Wrote %d positions from each end (%d lines) to '%s'\n",npos,8*npos,mypars->NGSNGS_mis_out);
  return 0;
}

#ifdef __WITH_MAIN__
int main(int argc,char **argv){
    main_Mis(argc,argv); 
    return 0;
}
#endif
//g++ MapDMGmis.cpp -std=c++11 -lm -lz -D __WITH_MAIN__ -o MisConvert
