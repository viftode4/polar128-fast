#include <iostream>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
#include "generator_decoder.hpp"
#include "upstream/osd.hh"
#include <random>
#include <fstream>
#include <iostream>
#include <vector>
#include <ctime>
#include <algorithm>
static int IDX[64];static int HIST[40];
static uint8_t crc8(const int*bits,int n){uint8_t c=0;for(int i=0;i<n;i++){int fb=((c>>7)&1)^bits[i];c<<=1;if(fb)c^=0x07;}return c;}
static bool crc_word(__uint128_t x){int u[128];for(int j=0;j<128;j++)u[j]=(x>>j)&1;
  for(int s=1;s<128;s<<=1)for(int j=0;j<128;j++)if(!(j&s))u[j]^=u[j|s];
  int m[56];for(int r=0;r<56;r++)m[r]=u[IDX[r]];uint8_t c=crc8(m,56);for(int k=0;k<8;k++)if(((c>>(7-k))&1)!=u[IDX[56+k]])return false;return true;}
static int syn_naive(__uint128_t x){int u[128];for(int j=0;j<128;j++)u[j]=(x>>j)&1;
  for(int s=1;s<128;s<<=1)for(int j=0;j<128;j++)if(!(j&s))u[j]^=u[j|s];
  int m[56];for(int r=0;r<56;r++)m[r]=u[IDX[r]];uint8_t c=crc8(m,56);int sy=0;for(int k=0;k<8;k++)sy|=(((c>>(7-k))&1)^u[IDX[56+k]])<<k;return sy;}
static uint8_t TAB[16][256];
static void build_tab(){for(int b=0;b<16;b++)for(int v=0;v<256;v++){__uint128_t x=(__uint128_t)v<<(8*b);TAB[b][v]=0;int sy=0;
  for(int i=0;i<8;i++)if(v>>i&1)sy^=syn_naive((__uint128_t)1<<(8*b+i));TAB[b][v]=sy;}}
static bool crc_fast(__uint128_t x){uint8_t r=0;for(int b=0;b<16;b++)r^=TAB[b][(uint8_t)(x>>(8*b))];return r==0;}
static bool crc_osd(const int8_t*cw,const int16_t*perm){__uint128_t x=0;for(int i=0;i<128;i++)if(cw[i])x|=(__uint128_t)1<<perm[i];return crc_fast(x);}
static int64_t cpu(){timespec t;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t);return t.tv_sec*1000000000LL+t.tv_nsec;}
int main(int argc,char**argv){
    double snr=atof(argv[1]);unsigned long seed=atol(argv[2]);int frames=atoi(argv[3]);
    std::array<int8_t,128*64> G{};std::ifstream f("gen.txt");for(auto&x:G){int b;f>>b;x=b;}
    using D=fast128::GeneratorDecoder<128>;
    D fast(G);{std::ifstream fi("idx.txt");for(int&x:IDX)fi>>x;}build_tab();{std::mt19937_64 r2(5);for(int i=0;i<20000;i++){__uint128_t x=((__uint128_t)r2()<<64)|r2();if(i%3==0)x=0;if((crc_fast(x))!=crc_word(x)){fprintf(stderr,"MISMATCH\n");return 3;}}}fast128::g_crcfn=crc_fast;fast128::g_crc=true;CODE::g_osdcrc=crc_osd;
    CODE::OrderedStatisticsDecoder<128,64,2> o2; CODE::OrderedStatisticsDecoder<128,64,3> o3;
    std::mt19937_64 rng(seed);std::normal_distribution<double> nd;
    double v=1.0/(2*0.5*std::pow(10,snr/10)); double sg=std::sqrt(v);
    double scale=2.0/(24*v);
    int fe[3]={0,0,0};int64_t t[3]={0,0,0};std::vector<int64_t> tt[3];
    int mlerr[3]={0,0,0},bestbeat=0;int agree=0,wrongvalid[3]={0,0,0};
    for(int i=0;i<frames;i++){
        uint8_t msg[8]{};{int mb[56];for(int r=0;r<56;r++){mb[r]=rng()&1;if(mb[r])msg[r/8]|=1<<(r%8);}uint8_t c=crc8(mb,56);for(int k=0;k<8;k++)if((c>>(7-k))&1)msg[(56+k)/8]|=1<<((56+k)%8);}
        // codeword
        uint8_t cw[16]{};
        for(int r=0;r<64;r++)if(msg[r/8]>>(r%8)&1)for(int j=0;j<128;j++)if(G[r*128+j])cw[j/8]^=0x80>>(j%8);
        int8_t soft[128];std::array<int8_t,128> sa;
        for(int j=0;j<128;j++){int b=cw[j/8]>>(7-j%8)&1;double y=(1-2*b)+sg*nd(rng);int q=(int)std::lround(24*y);q=std::max(-127,std::min(127,q));soft[j]=q;sa[j]=q;}
        {__uint128_t tr=0;for(int j=0;j<128;j++)if(cw[j/8]>>(7-j%8)&1)tr|=(__uint128_t)1<<j;fast128::g_truth=tr;}
        uint8_t out[3][16]{};
        int order[3]={0,1,2};
        std::rotate(order,order+(i%3),order+3);
        for(int a:order){
            int64_t s=cpu();
            if(a==0){std::array<uint8_t,16> o;o.fill(0);fast.decode(o,sa,scale);std::copy(o.begin(),o.end(),out[0]);}
            else if(a==1){if(!getenv("NOOSD"))o2(out[1],soft,G.data());}
            else {if(!getenv("NOOSD"))o3(out[2],soft,G.data());}
            int64_t d=cpu()-s;t[a]+=d;tt[a].push_back(d);
        }
        auto metric=[&](const uint8_t*w){long m=0;for(int j=0;j<128;j++){int b=w[j/8]>>(7-j%8)&1;m+=(1-2*b)*soft[j];}return m;};
        long ms=metric(cw);long best=ms;for(int a=0;a<3;a++)best=std::max(best,metric(out[a]));
        if(best>ms)bestbeat++;
        if(!std::equal(out[0],out[0]+16,cw)){int o=fast128::g_order;HIST[o<0?39:o]++;}
        for(int a=0;a<3;a++){bool ok=true;if(!std::equal(out[a],out[a]+16,cw)&&metric(out[a])>=ms)mlerr[a]++;for(int k=0;k<16;k++)if(out[a][k]!=cw[k])ok=false;if(!ok)fe[a]++;}
    }
    printf("truth free-flip order among Fast FEs:");for(int q=0;q<20;q++)printf(" %d",HIST[q]);printf("\n");
    const char*nm[3]={"Fast","OSD2","OSD3"};
    for(int a=0;a<3;a++){std::sort(tt[a].begin(),tt[a].end());printf("%s snr %.1f seed %lu n %d FE %d outMetric>=sent %d bestKnownBeatsSent %d meanus %.1f p99us %.1f\n",nm[a],snr,seed,frames,fe[a],mlerr[a],bestbeat,t[a]/1e3/frames,tt[a][frames*99/100]/1e3);}
}
