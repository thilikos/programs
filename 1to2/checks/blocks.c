/* stdin: graph6, 2-connected graphs. For each graph B with n vertices and m edges, M[k] = maximum number of edges of a
   connected proper minor with k vertices. lo = max M[k]/k, hi = min over k<n of (m-M[k])/(n-k).
   Print B and M[1..n] if lo < hi (then B is a block of a graph of F_{>r} only for lo <= r < hi). */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int n,m,M[20]; static int eu[80],ev[80]; static unsigned nb[20]; static long ln,ld,hn,hd; static int bad;
static void upd(int k,int e){ if(e<=M[k]) return; M[k]=e;
  if((long)e*ld>ln*k){ln=e;ld=k;}
  if(k<n && (long)(m-e)*hd<hn*(n-k)){hn=m-e;hd=n-k;}
  if(ln*hd>=hn*ld) bad=1; }
/* parts: rep[v]; adj[p] = parts adjacent to p; forb[p] = parts that must stay different from p */
static void rec(int k,unsigned alive,const unsigned *adj,const unsigned *forb){
  if(bad) return;
  int p,q=-1; for(p=0;p<n;p++) if(alive>>p&1){ unsigned c=adj[p]&~forb[p]; if(c){ q=__builtin_ctz(c); break; } }
  if(q<0) return;
  /* contract p,q */
  { unsigned a[20],f[20]; memcpy(a,adj,sizeof a); memcpy(f,forb,sizeof f); unsigned bp=1u<<p,bq=1u<<q; int x,e=0;
    a[p]=(a[p]|a[q])&~(bp|bq); f[p]=(f[p]|f[q])&~(bp|bq);
    unsigned al=alive&~bq;
    for(x=0;x<n;x++) if((al>>x&1)&&x!=p){ if(a[x]&bq) a[x]=(a[x]&~bq)|bp; if(f[x]&bq) f[x]=(f[x]&~bq)|bp; }
    for(x=0;x<n;x++) if(al>>x&1) e+=__builtin_popcount(a[x]);
    upd(k-1,e/2); rec(k-1,al,a,f); }
  /* keep p,q in different parts */
  { unsigned f[20]; memcpy(f,forb,sizeof f); f[p]|=1u<<q; f[q]|=1u<<p; rec(k,alive,adj,f); } }
int main(int ac,char**av){ int mt=ac>1?atoi(av[1]):1; char s[128]; long rd=0,tri=0,out=0;
  while(fgets(s,sizeof s,stdin)){ rd++; n=s[0]-63; m=0; memset(nb,0,sizeof nb); int i,j,k=0;
    for(j=1;j<n;j++) for(i=0;i<j;i++,k++) if((s[1+k/6]-63)>>(5-k%6)&1){ eu[m]=i; ev[m]=j; m++; nb[i]|=1u<<j; nb[j]|=1u<<i; }
    for(i=0;i<m;i++) if(__builtin_popcount(nb[eu[i]]&nb[ev[i]])<mt) break; if(i<m) continue; tri++;
    memset(M,-1,sizeof M); bad=0; ln=0; ld=1; hn=1000; hd=1; upd(1,0); upd(n,m-1);
    unsigned z[20]={0}; rec(n,(1u<<n)-1,nb,z); if(bad) continue; out++;
    s[strcspn(s,"\n")]=0; printf("%s %d %d",s,n,m); for(i=1;i<=n;i++) printf(" %d",M[i]); printf("\n"); }
  fprintf(stderr,"read %ld, every edge in a triangle %ld, printed %ld\n",rd,tri,out); return 0; }
