// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "stripe.h"
using namespace stripe;
namespace {
static H table[symbols], rows[4][symbols];
static U stabs[symbols],checks[2][12];
static U faults[4],bad[4];
static inline U count(U x){return U(std::popcount(x));}
static U gen(U i){
    U m=0;
    for(int j=0;j<12;j++)if((i>>j)&1) m^=checks[1][j];
    return m;
}
static void layout(){
    for(int j=0;j<12;j++){
        checks[0][j]=plaquette(j);
        // Rotate the measuring checks back to obtain the stabilizers
        // correcting this sector. The set is invariant under 180 degrees.
        checks[1][j]=rotate(checks[0][j]);
    }
    for(U m:checks[1])for(U n:checks[0])CHK(parity(m&n)==0);
    for(int a=0;a<2;a++){
        U v[25]={};int rank=0;
        for(U row:checks[a]){
            while(row){
                U i=U(std::countr_zero(row));
                if(!v[i]){rank++;v[i]=row;break;}
                row^=v[i];
            }
        }
        CHK(rank==12);
    }
    // Independent set of all stabilizers, for checking the correction.
    for(int i=0;i<symbols;i++){
        stabs[i]=gen(i);CHK(syndrome(stabs[i])==0);
        CHK(!parity(stabs[i]&0x108421u));
    }
    for(int i=1;i<symbols;i++)CHK(stabs[i]);
    CHK(!syndrome(31u)&&parity(31u&0x108421u));
    puts("rotated d=5 sites=25 rankX=12 rankZ=12 commutators=144 generator_products=4096");
}
static bool stabilizer(U x){
    for(U v:stabs)if(v==x)return true;
    return false;
}
static void visit(U x,U z,int depth,U start){
    faults[depth]++;
    U s=syndrome(x)|(syndrome(z)<<16);
    U f=bits(s);
    U rx=x^frame(f&8191u),rz=z^frame(f>>16);
    CHK(!syndrome(rx)&&!syndrome(rz));
    bool failed=parity(rx&0x108421u)||parity(rz&0x108421u);
    if(depth<=2){CHK(!failed);CHK(stabilizer(rx)&&stabilizer(rz));}
    bad[depth]+=failed;
    if(depth==3)return;
    for(U i=start;i<25;i++)for(int a=1;a<4;a++){
        U q=1u<<i;
        visit(x^((a&1)?q:0),z^((a&2)?rotate(q):0),depth+1,i+1);
    }
}
static U weight(const Image& w,U row,U k){
    U f=(w.a[row*8+k/8]>>(4*(k%8)))&15;
    CHK(f==0||f==2);return f/2;
}
static U scale(const Image& w,U g){
    U a=(w.sa>>(g*8))&255,b=(w.sb>>(g*8))&255;
    CHK(a>0 && b>0 && !(a%8) && !(b%8));
    int e=int(a/8+b/8)-14;CHK(e>=0&&e<=8);
    return 1u<<e;
}
static U chip(const Image& w,U p,U s,U& high){
    U u=0;
    for(U i=0;i<4;i++){
        U y=0;
        U row=(p/2)*8+2*i+(p%2);
        for(U g=0;g<3;g++){
            U v=0;
            for(U j=0;j<4;j++)v+=weight(w,row,16*g+p*4+j)*((s>>(4*g+j))&1u);
            y+=v*scale(w,g);
        }
        high=high<y?y:high;
        u|=take(y)<<i;
    }
    return finish(u);
}
static void exhaust(){
    Image w;compile(w);
    for(U r=0;r<16;r++)for(U col=0;col<64;col++){
        U group=col%16/4;
        CHK(!weight(w,r,col) || (group==(r/8)*2+r%2 && col/16!=3));
    }
    U high=0;
    for(U s=0;s<symbols;s++){
        for(U p=0;p<4;p++){
            U out=chip(w,p,s,high);
            rows[p][s]=H(out);CHK(out==reference(s));
            CHK(syndrome(frame(out))==s);
        }
        CHK(frame(bits(s))==frame(table[s]));
    }
    CHK(high==292);
    for(U s=0;s<256;s++){
        U v=spread(s);
        for(int i=0;i<8;i++)CHK(((v>>(4*i))&15)==2*((s>>i)&1));
    }
    for(U i=0;i<(1u<<24);i++){
        U a=i&4095,b=i>>12;
        U s=data(i);
        U r=rows[0][a]|(U(rows[1][b])<<16);
        CHK(r==bits(s) && r==lut(s,table));
        for(int k=0;k<4;k++){
            U expected=((a>>(4*k))&15)|(((b>>(4*k))&15)<<4);
            CHK(band(s,4*k)==spread(expected));
        }
    }
    printf("compiled_rows=16 opcodes_E2M1=%zu bytes_scales=8 peak=%u syndrome_pairs=16777216 errors=0\n",sizeof w.a,high);
    for(int j=0;j<3;j++){
        Image u=w;
        if(!j)u.a[0]^=2;
        if(j==1)u.sa^=8;
        if(j==2){U v=u.a[0];u.a[0]=u.a[8];u.a[8]=v;}
        U mismatch=0;
        for(U s=0;s<symbols;s++)mismatch+=chip(u,0,s,high)!=reference(s);
        printf("control=%s changed_first_lane=%u\n",j==0?"weight_byte":j==1?"scale_byte":"swap_rows",mismatch);
        CHK(mismatch);
    }
}
}
int main(){
    init(table);layout();exhaust();visit(0,0,0,0);
    for(int n=0;n<=3;n++)printf("Pauli_weight=%d tested=%u logical_failures=%u\n",n,faults[n],bad[n]);
    CHK(faults[0]+faults[1]+faults[2]==2776 && faults[3]==62100 && bad[3]);
    U logical=7^frame(bits(syndrome(7)));
    CHK(logical==31 && !stabilizer(logical));
    puts("X[0,1,2] leaves X[0..4]: zero syndrome but logical. stripe_cpu=PASS");
}
