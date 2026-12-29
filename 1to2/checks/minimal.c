/* usage: minimal p q s < graphs (graph6, connected).  Let r = p/q.  The program prints the graphs that have density greater than r
   (s = 0) or at least r (s = 1), and all proper minors of which do not have this property.  It tests all contractions of the
   graph; it does not use blocks. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n; static long p,q; static int strict,bad;
static int over(int k,int e){ long d=(long)e*q-p*k; return strict? d>=0 : d>0; }
static void rec(int k,unsigned al,const unsigned*A,const unsigned*F){ if(bad)return; int i,j=-1;
 for(i=0;i<n;i++) if(al>>i&1){unsigned c=A[i]&~F[i]; if(c){j=__builtin_ctz(c);break;}} if(j<0)return;
 {unsigned a[20],f[20];memcpy(a,A,sizeof a);memcpy(f,F,sizeof f);unsigned bi=1u<<i,bj=1u<<j;int x,e=0;a[i]=(a[i]|a[j])&~(bi|bj);f[i]=(f[i]|f[j])&~(bi|bj);unsigned l=al&~bj;
 for(x=0;x<n;x++)if((l>>x&1)&&x!=i){if(a[x]&bj)a[x]=(a[x]&~bj)|bi;if(f[x]&bj)f[x]=(f[x]&~bj)|bi;}
 for(x=0;x<n;x++)if(l>>x&1)e+=__builtin_popcount(a[x]); if(over(k-1,e/2)){bad=1;return;} rec(k-1,l,a,f);}
 {unsigned f[20];memcpy(f,F,sizeof f);f[i]|=1u<<j;f[j]|=1u<<i;rec(k,al,A,f);}}
int main(int c,char**v){p=atol(v[1]);q=atol(v[2]);strict=atoi(v[3]);char s[128];
 while(fgets(s,sizeof s,stdin)){n=s[0]-63;unsigned A[20]={0},z[20]={0};int i,j,k=0,m=0;
  for(j=1;j<n;j++)for(i=0;i<j;i++,k++)if((s[1+k/6]-63)>>(5-k%6)&1){A[i]|=1u<<j;A[j]|=1u<<i;m++;}
  if(!over(n,m)||over(n,m-1))continue; bad=0;
  /* quick test: every edge contraction */
  for(i=0;i<n&&!bad;i++)for(j=i+1;j<n;j++)if(A[i]>>j&1)if(over(n-1,m-1-__builtin_popcount(A[i]&A[j]))){bad=1;break;}
  if(!bad)rec(n,(1u<<n)-1,A,z); if(!bad)fputs(s,stdout);} }
