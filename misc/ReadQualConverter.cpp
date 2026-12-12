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
  const char *ART_qual_nt_profile_in;
  const char *NGSNGS_qual_nt_profile_out;
}argStruct;

int help_page(FILE *fp){
  fprintf(fp,"Read Quality Profile converter - converting ART profiles to NGSNGS format\n\n");
  fprintf(fp,"Usage\n./QualConvert -i <ART platform profile> -o <NGSNGS quality profile>\n");
  fprintf(fp,"\nExample\n./QualConvert -i ../data/quality/hiseq2500_l150_r1_counts.txt.gz -o hiseq2500_l150_r1_cdf.txt\n");
  fprintf(fp,"./QualConvert --input ../data/quality/hiseq2500_l150_r1_counts.txt.gz --output hiseq2500_l150_r1_cdf.txt\n");
  fprintf(fp,"\nOptions: \n");
  fprintf(fp,"-h | --help: \t Print help page.\n");
  fprintf(fp,"-v | --version:  Print version.\n\n");
  fprintf(fp,"-i | --input: \t ART platform profile intput in .txt or .txt.gz format.\n");
  fprintf(fp,"-o | --output: \t NGSNGS nucletide quality profile in .txt format.\n");
  exit(1);
  return 0;
}

argStruct *getpars(int /*argc*/,char ** argv){
  argStruct *mypars = new argStruct;
  mypars->ART_qual_nt_profile_in = NULL;
  mypars->NGSNGS_qual_nt_profile_out = NULL;
  ++argv;
  while(*argv){
    //fprintf(stderr,"ARGV %s\n",*argv);
    if(strcasecmp("-i",*argv)==0 || strcasecmp("--input",*argv)==0){
      mypars->ART_qual_nt_profile_in = strdup(*(++argv));
    }
    else if(strcasecmp("-o",*argv)==0 || strcasecmp("--output",*argv)==0){
      mypars->NGSNGS_qual_nt_profile_out = strdup(*(++argv));
    }
    else{
      fprintf(stderr,"unrecognized input option %s, see NGSNGS help page\n\n",*(argv));
      exit(1);
    }
    ++argv;
  }
  return mypars;
}

// One line of the NGSNGS profile from the two lines of a base and a position in the ART profile: its
// qualities, and the cumulative count of each. A line of ART has only the qualities that were seen there,
// so the columns are matched by quality, not by position: column q of the output is P(quality <= q), the
// cumulative count of the highest quality <= q over the total. Once it has reached 1 the rest are 0, as
// in the profiles made before.
static void write_cdf_line(FILE *fp,const char *qual_line,const char *count_line,const int *full_qual,int col_no){
    std::vector<int> quals;
    std::vector<double> counts;
    char *q = strdup(qual_line), *c = strdup(count_line);
    char *qsave = NULL, *csave = NULL;
    strtok_r(q,"\t\n",&qsave); strtok_r(NULL,"\t\n",&qsave); // the base and the position
    strtok_r(c,"\t\n",&csave); strtok_r(NULL,"\t\n",&csave);
    char *qt, *ct;
    while((qt = strtok_r(NULL,"\t\n",&qsave)) != NULL && (ct = strtok_r(NULL,"\t\n",&csave)) != NULL){
        quals.push_back(atoi(qt));
        counts.push_back(atof(ct));
    }
    free(q);
    free(c);
    if(quals.empty() || counts.back() <= 0){
        fprintf(stderr,"\t-> A line of the ART quality profile has no counts: %s",count_line);
        exit(1);
    }
    double total = counts.back();
    size_t k = 0;      // the qualities of the line up to the column
    double prev = 0;   // the value of the column before
    for(int col = 0; col < col_no; col++){
        while(k < quals.size() && quals[k] <= full_qual[col])
            k++;
        double cdf = k > 0 ? counts[k-1]/total : 0;
        fprintf(fp,"%e \t",prev == 1.0 ? 0.0 : cdf);
        prev = cdf;
    }
    fprintf(fp,"\n");
}

int main_qual(int argc,char **argv){
    argStruct *mypars = NULL;
    if(argc==1||(argc==2&&(strcasecmp(argv[1],"--version")==0||strcasecmp(argv[1],"-v")==0||
                            strcasecmp(argv[1],"--help")==0||strcasecmp(argv[1],"-h")==0))){
        help_page(stderr);
        return 0;
    }
    else{
        mypars = getpars(argc,argv);
        const char* ART_input = mypars->ART_qual_nt_profile_in;
        const char* NGSNGS_output = mypars->NGSNGS_qual_nt_profile_out; //"chr22_out";

        int count_line = 0;
        int qual_line = 1;
        int* ObsQS = new int[256]();
        int col_no = 0;
        int FullQual[256];
        const int length = 6000;
        char buf[length];
        // the quality line is kept from one line of the profile to the next, and each copy
        // must hold a whole line of buf
        char Qual_line[length];
        gzFile gz = Z_NULL;

        // IDENTIFY NUMBER OF QUALITIES
        gz = gzopen(ART_input,"r");
        if(gz == Z_NULL){
          fprintf(stderr,"\t-> Could not open the ART quality profile '%s'\n",ART_input);
          exit(1);
        }
        while(gzgets(gz,buf,length)){
            qual_line++;
            if (qual_line % 2){continue;}
            if (buf[0] == '.'){continue;}
            if (buf[0] == 'N'){continue;}
            else{
                strtok(buf,"\t");
                strtok(NULL,"\t");
                char* tok;
                while(((tok = strtok(NULL,"\t")))){ObsQS[atoi(tok)] = atoi(tok);}
            }
        }
        gzclose(gz);

        //Create the read quality file
        FILE *ReadQual_2 = fopen(NGSNGS_output, "w");
        for (int elem=0; elem<256; ++elem){
            if (ObsQS[elem] != 0){
                FullQual[col_no]=ObsQS[elem]; // creating an integer array only with qualities
                col_no++; //count the total number of qualities
                // save the first line of read qualities
                fprintf(ReadQual_2,"%d \t",elem);
            }
        }
        fprintf(ReadQual_2,"\n");

        // save the second line of probabilities
        for (int elem=0; elem<256; ++elem){
            if (ObsQS[elem] != 0){
                double prob = pow(10.0,(-ObsQS[elem]/10.0));
                fprintf(ReadQual_2,"%f \t",prob);
            }
        }
        fprintf(ReadQual_2,"\n");

        // open the file with quality counts again to get a new buffer
        gz = gzopen(ART_input,"r");
        if(gz == Z_NULL){
          fprintf(stderr,"\t-> Could not open the ART quality profile '%s'\n",ART_input);
          exit(1);
        }

        while(gzgets(gz,buf,length)){
            count_line++;
            if (buf[0] == '.'){continue;}
            else if (buf[0] == 'N'){
                // N gets the lowest quality
                if (count_line % 2){
                    fprintf(ReadQual_2,"%e \t",1.00);
                    for (int i = 1; i < col_no; i++){
                        fprintf(ReadQual_2,"%e \t",0.00);
                    }
                    fprintf(ReadQual_2,"\n");
                }
            }
            else if (count_line % 2){
                /* the two lines of a base and a position, its qualities and their cumulative counts, e.g.
                A	149	3	16	23	28	34	38
                A	149	1	74819	159483	424774	1715784	3111091
                */
                snprintf(Qual_line, sizeof Qual_line, "%s", buf);
            }
            else{
                write_cdf_line(ReadQual_2,Qual_line,buf,FullQual,col_no);
            }
        }
        fclose(ReadQual_2);
        gzclose(gz);
        delete[] ObsQS;
    }
    return 0;
}

#ifdef __WITH_MAIN__
int main(int argc,char **argv){
    main_qual(argc,argv); 
    return 0;
}
#endif

//g++ ReadQualConverter.cpp -std=c++11 -lm -lz -I /maps/projects/lundbeck/scratch/wql443/WP1/htslib/ /maps/projects/lundbeck/scratch/wql443/WP1/htslib/libhts.a -lpthread -lhts -lgsl -lgslcblas -lm -o QualConvert
//g++ ReadQualConverter.cpp -std=c++11 -lz -lm -I/maps/projects/lundbeck/scratch/wql443/WP1/htslib -D__WITH_MAIN__ -o QualConvert
//./QualConvert -i ../data/quality/hiseq2500_l150_r1_counts.txt.gz -o hiseq2500_l150_r1_cdf.txt
