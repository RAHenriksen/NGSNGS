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

// one line of the -mf format: the cumulative probabilities of becoming A, T, G and C
static void add_mf_line(std::string &block,double a,double at,double atg){
  char line[256];
  snprintf(line,sizeof line,"%lf \t%lf \t%lf \t%lf\n",a,at,atg,1.000);
  block += line;
}

typedef struct{
  const char *MetaDMG_mis_in;
  const char *NGSNGS_mis_out;
}argStruct;

int help_page(FILE *fp){
  fprintf(fp,"Misincorporation converter - converting MetaDamage misincorporation files into NGSNGS misincorporation format\n");
  fprintf(fp,"Creates a global genome misincorporation file - not chromosome specific.\n\n");
  fprintf(fp,"Usage\n./MetaMisConvert -i <MetaDamage Misincorporation file> -o <NGSNGS misincorporation file>\n");
  fprintf(fp,"\nExample\n./MetaMisConvert -i MetaNtSub.txt -o NGSNGS_mis.txt\n");
  fprintf(fp,"./MetaMisConvert --input MetaNtSub.txt --output NGSNGS_mis.txt\n");
  fprintf(fp,"\nOptions: \n");
  fprintf(fp,"-h | --help: \t Print help page.\n");
  fprintf(fp,"-v | --version:  Print version.\n\n");
  fprintf(fp,"-i | --input: \t MetaDamage misincorporation input file in .txt or .txt.gz format.\n");
  fprintf(fp,"-o | --output: \t NGSNGS misincorporation output file in .txt format.\n");
  exit(1);
  return 0;
}

argStruct *getpars(int /*argc*/,char ** argv){
  argStruct *mypars = new argStruct;
  mypars->MetaDMG_mis_in = NULL;
  mypars->NGSNGS_mis_out = NULL;
  ++argv;
  while(*argv){
    //fprintf(stderr,"ARGV %s\n",*argv);
    if(strcasecmp("-i",*argv)==0 || strcasecmp("--input",*argv)==0){
      mypars->MetaDMG_mis_in = strdup(*(++argv));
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

int main_Mis(int argc,char **argv){
    argStruct *mypars = NULL;
    if(argc==1||(argc==2&&(strcasecmp(argv[1],"--version")==0||strcasecmp(argv[1],"-v")==0||
                            strcasecmp(argv[1],"--help")==0||strcasecmp(argv[1],"-h")==0))){
        help_page(stderr);
        return 0;
    }
    else{
        mypars = getpars(argc,argv);
        const char* MetaDMG_mis_in = mypars->MetaDMG_mis_in;
        const char* NGSNGS_output = mypars->NGSNGS_mis_out;

        // metaDMG-cpp print writes per line: name, number of alignments, direction (5' or 3'),
        // position, and 16 values (frequencies, or counts with -countout) in the order
        // AA AC AG AT CA CC CG CT GA GC GG GT TA TC TG TT (reference base, read base)
        const int length = 6000;
        char buf[length];
        std::string blocks[2][4];      // [5' end, 3' end][A, T, G, C]: the -mf blocks
        int npos[2] = {0,0};
        std::string name;

        gzFile gz = gzopen(MetaDMG_mis_in,"r");
        if(gz == Z_NULL){
          fprintf(stderr,"\t-> Could not open the metaDMG misincorporation file '%s'\n",MetaDMG_mis_in);
          exit(1);
        }
        int lineno = 0;
        while(gzgets(gz,buf,length)){
          lineno++;
          if(buf[0]=='#' || strncmp(buf,"taxid\t",6)==0 || strncmp(buf,"Reference\t",10)==0 || strncmp(buf,"FunkyName\t",10)==0)
            continue;                  // header
          char *tok = strtok(buf,"\t\n");
          if(tok == NULL)
            continue;                  // empty line
          std::string this_name = tok;
          strtok(NULL,"\t\n");         // number of alignments
          char *dir = strtok(NULL,"\t\n");
          char *postok = strtok(NULL,"\t\n");
          double v[16];
          int n = 0;
          while(n<16 && (tok = strtok(NULL,"\t\n")))
            v[n++] = atof(tok);
          if(dir == NULL || postok == NULL || n != 16){
            fprintf(stderr,"\t-> Line %d of '%s' does not have a name, the number of alignments, a direction, a position and 16 values\n",lineno,MetaDMG_mis_in);
            exit(1);
          }
          if(name.empty())
            name = this_name;
          else if(name != this_name){
            fprintf(stderr,"\t-> '%s' has more than one reference/taxid ('%s' and '%s'); print a single one with metaDMG-cpp print -r <id>\n",MetaDMG_mis_in,name.c_str(),this_name.c_str());
            exit(1);
          }
          int end = dir[0]=='5' ? 0 : (dir[0]=='3' ? 1 : -1);
          if(end < 0){
            fprintf(stderr,"\t-> Line %d of '%s' has the direction '%s'; expected 5' or 3'\n",lineno,MetaDMG_mis_in,dir);
            exit(1);
          }
          if(atoi(postok) != npos[end]){
            fprintf(stderr,"\t-> Line %d of '%s' has position %s at the %c' end; expected %d (positions must start at 0 and be consecutive)\n",lineno,MetaDMG_mis_in,postok,dir[0],npos[end]);
            exit(1);
          }
          npos[end]++;

          // the rows of the reference bases A, T, G, C (the -mf order) start at columns 0, 12, 8, 4;
          // within a row the read bases are A, C, G, T
          const int row[4] = {0,12,8,4};
          for(int b=0;b<4;b++){
            double r[4] = {v[row[b]],v[row[b]+1],v[row[b]+2],v[row[b]+3]};
            double sum = r[0]+r[1]+r[2]+r[3];
            if(sum <= 0){              // no data: the base stays itself
              r[0] = r[1] = r[2] = r[3] = 0;
              r[row[b]/4] = 1;
              sum = 1;
            }
            double toA = r[0]/sum, toG = r[2]/sum, toT = r[3]/sum;
            add_mf_line(blocks[end][b], toA, toA+toT, toA+toT+toG);
          }
        }
        gzclose(gz);

        if(npos[0] == 0 || npos[0] != npos[1]){
          fprintf(stderr,"\t-> '%s' has %d positions at the 5' end and %d at the 3' end; they must be the same and above 0\n",MetaDMG_mis_in,npos[0],npos[1]);
          exit(1);
        }

        FILE *MetaDMGMis = fopen(NGSNGS_output, "w");
        if(MetaDMGMis == NULL){
          fprintf(stderr,"\t-> Could not open the output file '%s'\n",NGSNGS_output);
          exit(1);
        }
        for(int end=0;end<2;end++)
          for(int b=0;b<4;b++)
            fprintf(MetaDMGMis,"%s",blocks[end][b].c_str());
        fclose(MetaDMGMis);
    }
    return 0;
}

#ifdef __WITH_MAIN__
int main(int argc,char **argv){
    main_Mis(argc,argv); 
    return 0;
}
#endif
//g++ MapDMGmis.cpp -std=c++11 -lm -lz -D __WITH_MAIN__ -o MetaMisConvert
