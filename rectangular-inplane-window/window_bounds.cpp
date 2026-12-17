// Directed binary64 interval arithmetic; compile with -fno-fast-math -ffp-contract=off.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <limits>
using std::array;

static_assert(std::numeric_limits<double>::is_iec559);
struct I {
    double l,h;
    I(double x=0):l(x),h(x){}
    I(double l_,double h_):l(l_),h(h_){assert(l_<=h_);}
};
double dn(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
I operator+(I a,I b){return{dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a){return{-a.h,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
    return{dn(std::min({x,y,z,w})),up(std::max({x,y,z,w}))};
}
I operator/(I a,I b){
    assert(b.l>0 || b.h<0);
    return a*I(dn(1/b.h),up(1/b.l));
}
I ipow(I a,int n){I y(1);for(int j=0;j<n;++j)y=y*a;return y;}
I isqrt(I a){assert(a.l>0);return{dn(sqrt(a.l)),up(sqrt(a.h))};}
I rat(int p,int q){return I(p)/I(q);}
I plusminus(I a,I t){return a+I(-t.h,t.h);}

struct D {
    I x,y;
    D(double r=0):x(r),y(0){}
    D(I r,I s=0):x(r),y(s){}
};
D operator+(D a,D b){return{a.x+b.x,a.y+b.y};}
D operator-(D a,D b){return{a.x-b.x,a.y-b.y};}
D operator*(D a,D b){return{a.x*b.x,a.y*b.x+a.x*b.y};}
D operator/(D a,D b){
    I z=a.x/b.x;
    return{z,(a.y-z*b.y)/b.x};
}
D power_inv(D Q,int u){
    I z=I(1)/ipow(Q.x,u);
    return{z,I(-u)*z*Q.y/Q.x};
}

enum J { LX,TX,TY,LY,C,EX,EY,ALX2,ALY2,NUM };
using H= array<D,NUM>;
struct Raw {H a,b;};

Raw forces(I x,int R){
    D h(x,I(1)),h2=h*h;Raw out{};
    for(int m=0;m<=R;m++)for(int n=0;n<=R;n++){
        if(m==0 && n==0)continue;
        int W=(m?2:1)*(n?2:1), mm=m*m, nn=n*n, mn=m*n;
        D Q=D(mm)+D(nn)*h2;
        D px=D(mm)/Q,py=D(1)-px,pz=D(mn)*h/Q;
        for(int b=0;b<2;b++){
            H& S=b?out.b:out.a;
            int u=b?4:7, k=b?8:14;
            D z=power_inv(Q,u);
            D xx=z*(D(k)*px-D(1)), yy=z*(D(k)*py-D(1)), xy=z*D(k)*pz;
            S[LX]=S[LX]+D(.5*W*mm)*xx;
            S[TX]=S[TX]+D(.5*W*nn)*xx;
            S[TY]=S[TY]+D(.5*W*mm)*yy;
            S[LY]=S[LY]+D(.5*W*nn)*yy;
            S[C]=S[C]+D(W*mn)*xy;
            if(m%2)S[EX]=S[EX]+D(2*W)*yy;
            if(n%2)S[EY]=S[EY]+D(2*W)*xx;
            if(m==2)S[ALX2]=S[ALX2]+D(n?2:1)*yy;
            if(n==2)S[ALY2]=S[ALY2]+D(m?2:1)*xx;
        }
    }
    for(int b=0;b<2;b++){
        H& S=b?out.b:out.a;
        int u=b?4:7, k=b?8:14, norm=k-1;
        I site=I(8)/(I(2*u-2)*ipow(I(R),2*u-2));
        I ax=I(4)/(I(2*u-4)*ipow(I(R),2*u-4));
        I row=I(2)/(I(2*u-1)*ipow(I(R),2*u-1));
        for(int j=0;j<NUM;j++){
            I tail=j<EX?ax:(j<=EY?I(2)*site:row);
            S[j].x=plusminus(S[j].x,I(norm)*tail);
            S[j].y=plusminus(S[j].y,I(2*u*norm+k)*tail);
        }
    }
    return out;
}
H at(Raw z,D t){
    H b;
    for(int j=0;j<NUM;j++)b[j]=z.a[j]-t*z.b[j];
    return b;
}
I gain(H q){
    return isqrt(q[LX].x*q[LY].x)+isqrt(q[TX].x*q[TY].x)+q[C].x;
}
I gain_diff(H q,array<I,NUM> a){
    I f=isqrt(q[LX].x*q[LY].x),g=isqrt(q[TX].x*q[TY].x);
    return (a[LX]*q[LY].x+a[LY]*q[LX].x)/(I(2)*f)
         +(a[TX]*q[TY].x+a[TY]*q[TX].x)/(I(2)*g)+a[C];
}
I diag(H q){
    return q[LX].x+q[LY].x+q[TX].x+q[TY].x+I(2)*q[C].x;
}
void check_range(double& lymin,double& a2min,double& hmax,double& tmax,double& dmin){
    const int N=300;
    for(int i=0;i<N;i++){
        I l=rat(250*N+3*i,250*N),u=rat(250*N+3*(i+1),250*N);
        Raw z=forces(I(l.l,u.h),56);
        assert(z.b[EX].x.h<-2 && z.b[EY].x.h<-2);
        D tX=z.a[EX]/z.b[EX],tY=z.a[EY]/z.b[EY];
        assert(rat(147,100).h<tX.x.l && tX.x.h<1.5);
        assert((tX.y-tY.y).l>4);
        auto x=at(z,tX),u0=at(z,D(rat(77,50)));
        array<I,NUM> dh,dt;
        for(int j=0;j<NUM;j++){dh[j]=x[j].y;dt[j]=-z.b[j].x;}
        I g1=gain_diff(x,dh),g2=gain_diff(x,dt);
        if(!(g1.h<0 && g2.h<0))std::fprintf(stderr,"gain i=%d [%g,%g] [%g,%g]\n",i,g1.l,g1.h,g2.l,g2.h);
        assert(g1.h<0 && g2.h<0);
        assert(diag(at(z,D(0))).l>0 && diag(u0).h<0);
        for(const H* v:{&x,&u0}){
            const H& a=*v;
            for(int j:{LX,LY})assert(a[j].x.l>rat(2,5).h && a[j].x.h<2);
            for(int j:{TX,TY})assert(a[j].x.l>0 && a[j].x.h<rat(3,40).l);
            assert(a[C].x.h<-1 && a[C].x.l>-2);
            for(int j:{ALX2,ALY2})assert(a[j].x.l>rat(1,8000).h);
            lymin=std::min({lymin,a[LX].x.l,a[LY].x.l});
            a2min=std::min({a2min,a[ALX2].x.l,a[ALY2].x.l});
        }
        hmax=std::max(hmax,g1.h); tmax=std::max(tmax,g2.h);dmin=std::min(dmin,(tX.y-tY.y).l);
    }
    printf("whole parameter strip: min longitudinal %.12g, min second transverse row %.12g\n",lymin,a2min);
    printf("d/dh acoustic gain on X lower <= %.12g, partial d/dtau <= %.12g, X-Y slope >= %.12g\n",hmax,tmax,dmin);
}
void root_bounds(){
    I h[]={rat(10105963,10000000),rat(10105966,10000000)};
    for(int i=0;i<2;i++){
        Raw z=forces(h[i],144);
        D tX=z.a[EX]/z.b[EX];
        I g=gain(at(z,tX));
        assert(i==0?g.l>0:g.h<0);
        printf("h %.10g: acoustic gain on X interval [%.12g, %.12g], tauX [%.12g, %.12g]\n",
               h[i].l,g.l,g.h,tX.x.l,tX.x.h);
    }
}
int main(){
    double a=INFINITY,b=INFINITY,c=-INFINITY,d=-INFINITY,e=INFINITY;
    check_range(a,b,c,d,e);
    root_bounds();
}
