/* Sequential zlib skip on ONE mate. Print short windows at compressed offsets.
   No decompressed file is written; preserve original read names. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <zlib.h>
int main(int argc,char **argv){
 if(argc!=2)return 2;
 struct stat st;if(stat(argv[1],&st))return 2;
 gzFile f=gzopen(argv[1],"rb");if(!f)return 2;
 gzbuffer(f,262144);
 double positions[]={.13,.28,.40,.55,.68,.80,.96};
 static char buf[262145];int k=0,n;
 while(k<7 && (n=gzread(f,buf,sizeof(buf)-1))>0){
 if(gzoffset(f)<st.st_size*positions[k])continue;
 buf[n]=0;char *line=strchr(buf,'\n');int taken=0;
 while(line && taken<80){line++;char *end=strchr(line,'\n');if(!end)break;
 *end=0;if(!strncmp(line,"@SRR",4)){printf("%.2f\t%s\n",positions[k],line);taken++;}line=end;}
 if(taken!=80)return 3;k++;
 }
 gzclose(f);return k==7?0:4;
}
