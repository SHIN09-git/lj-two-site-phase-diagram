#define main local_window_entry
#include "../rectangular-inplane-window/window_bounds.cpp"
#undef main

array<I,2> X_curvature(I h,I t,int R){
    array<I,2> B{};
    for(int m=0;m<=R;m++)for(int n=0;n<=R;n++){
        if(!m && !n)continue;
        int W=(m?2:1)*(n?2:1), mm=m*m, nn=n*n;
        I Q=I(mm)+I(nn)*h*h,p=I(1)-I(mm)/Q;
        I y=(I(14)*p-I(1))/ipow(Q,7)-t*(I(8)*p-I(1))/ipow(Q,4);
        I b=y*I((m%2?-1:1)*W*.5);
        B[0]=B[0]+I(mm)*b;B[1]=B[1]+I(nn)*b;
    }
    I e=I(52)/(I(10)*ipow(I(R),10))+I(28)*t/(I(4)*ipow(I(R),4));
    return {plusminus(B[0],e),plusminus(B[1],e)};
}

int main(){
    I h(rat(10105963,10000000).l,rat(10105966,10000000).h);
    Raw z=forces(h,98);
    D X=z.a[EX]/z.b[EX];
    I V=-z.b[EX].x;
    auto c=X_curvature(h,X.x,98);
    I pi(rat(3141592,1000000).l,rat(3141593,1000000).h);
    I K=pi*pi*c[0]/V;
    auto x=at(z,X);
    array<I,NUM> dh,dt;
    for(int j=0;j<NUM;j++){dh[j]=x[j].y;dt[j]=-z.b[j].x;}
    I ratio=gain_diff(x,dt)/gain_diff(x,dh);
    assert(V.l>0 && c[0].l>0 && c[1].l>0 && K.l>0 && ratio.l>0);
    printf("dX in [%0.10g,%0.10g], horizontal curvature [%0.10g,%0.10g], vertical [%0.10g,%0.10g]\n",
           V.l,V.h,c[0].l,c[0].h,c[1].l,c[1].h);
    printf("odd tau lower relaxation coefficient [%0.10g,%0.10g]\n",K.l,K.h);
    I M=K*ratio;
    printf("odd aspect-correction coefficient [%0.10g,%0.10g]\n",M.l,M.h);
}
