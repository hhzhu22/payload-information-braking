
extern "C" __declspec(dllexport) unsigned long long ticks(){
 __builtin_ia32_lfence();auto t=__builtin_ia32_rdtsc();__builtin_ia32_lfence();return t;
}

// W7C extends W7B with full body second moments and initial sets.
// Paper 2. Time polynomial enclosures. Exact ZOH, mechanical proxy. W7 extension.
// Input decimal fields protected by intervals.











inline double abs(double x){return __builtin_fabs(x);}
inline double max(double x,double y){return x>y?x:y;}
inline double min(double x,double y){return x<y?x:y;}
inline double clamp(double x,double a,double b){return min(b,max(x,a));}
inline int nearest(double x){return int(x>=0?x+.5:x-.5);}

constexpr int D=4;
constexpr double tiny=1e-270, inflate=1.000000000001;
// IEEE 754 binary64, round to nearest, no fast math, finite quantities.
// Positive directed endpoints use the adjacent larger bit pattern.
inline double succ(double x){
 if(!(x>=0. && x<1.e240))__builtin_trap();
 unsigned long long a=__builtin_bit_cast(unsigned long long,x==0.?0.:x);
 return __builtin_bit_cast(double,a+1);
}
inline double plus(double a,double b){return (a+b)*1.000000000000002+1e-282;}
inline double times(double a,double b){return (a*b)*1.000000000000002+1e-282;}
inline double up(double a){return plus(times(a,inflate),tiny);}
inline double err(double x){return plus(times(abs(x),0x1p-52),tiny);}
inline double nextUp(double x){
 if(!(abs(x)<1.e240))__builtin_trap();
 if(x>=0)return succ(x);
 auto a=__builtin_bit_cast(unsigned long long,x);
 return __builtin_bit_cast(double,a-1);
}
// A full extra outward step after a single rounded subtraction.
inline double margin(double x){return -nextUp(-x);}

inline double ab(double x){return abs(x);}
struct T {
 double x[D+1],r;
 T(double z=0,double e=0):x{z},r(e){}
 double tail()const{double a=0;for(int i=1;i<=D;i++)a=plus(a,abs(x[i]));return a;}
 double norm()const{return plus(abs(x[0]),tail());}
 double mag()const{return plus(norm(),r);}
};
T operator+(const T&a,const T&b){
 T c;c.r=plus(a.r,b.r);for(int i=0;i<=D;i++){c.x[i]=a.x[i]+b.x[i];c.r=plus(c.r,err(c.x[i]));}return c;
}
T operator-(const T&a,const T&b){
 T c;c.r=plus(a.r,b.r);for(int i=0;i<=D;i++){c.x[i]=a.x[i]-b.x[i];c.r=plus(c.r,err(c.x[i]));}return c;
}
T operator*(const T&a,double b){
 T c;c.r=times(a.r,abs(b));for(int i=0;i<=D;i++){c.x[i]=a.x[i]*b;c.r=plus(c.r,err(c.x[i]));}return c;
}
T operator*(const T&a,const T&b){
 T c;c.r=plus(times(a.mag(),b.r),times(b.norm(),a.r));
 for(int i=0;i<=D;i++)for(int j=0;j<=D;j++){
   if(i+j>D){c.r=plus(c.r,times(abs(a.x[i]),abs(b.x[j])));continue;}
   double w=a.x[i]*b.x[j];c.r=plus(c.r,err(w));c.x[i+j]+=w;c.r=plus(c.r,err(c.x[i+j]));
 }
 return c;
}
struct Fail{const char *why;};
struct I{
 double z,e;
 I(double v=0,double r=0):z(v),e(r){}
 I(const T&t):z(t.x[0]),e(up(t.r+t.tail())){}
 double mag()const{return (abs(z)+e)*1.00000000000001+1.e-280;}
};
I operator+(I a,I b){double t=a.z+b.z;return I(t,(a.e+b.e+abs(t)*2.3e-16)*1.00000000000001+1.e-270);}
I operator-(I a,I b){double t=a.z-b.z;return I(t,(a.e+b.e+abs(t)*2.3e-16)*1.00000000000001+1.e-270);}
I operator*(I a,I b){double t=a.z*b.z;return I(t,(((abs(a.z)+a.e)*b.e+abs(b.z)*a.e)+abs(t)*2.3e-16)*1.00000000000001+1.e-270);}
I litI(double x){return I(x,plus(times(abs(x),0x1p-51),tiny));}
void base_trig(double v,I &sn,I &cs){
 // Reduce by an integer multiple of pi/2 in balls. pi/2 is inside [z-2e-16,z+2e-16].
 int n=nearest(v/1.5707963267948966);
 I x=I(v)-I(double(n))*I(1.5707963267948966,2.e-16);
 if(!(x.mag()<.8))__builtin_trap();
 I t=1;cs=1;sn=0;
 for(int k=1;k<=20;k++){
  t=t*x*litI((k%2?1.:-1.)/k);
  if(k%2)sn=sn+t;else cs=cs+t;
 }
 // 0.8^21/21! < 2e-22
 sn.e=plus(sn.e,2.e-22);cs.e=plus(cs.e,2.e-22);
 for(int j=0;j<((n%4+4)%4);j++){I t=sn;sn=cs;cs=I(-t.z,t.e);}
}
void trig(T q,T&s,T&c){
 if(!(q.mag()<32))__builtin_trap();
 I ss,cc;base_trig(q.x[0],ss,cc);
 double sn=ss.z,cs=cc.z,e=max(ss.e,cc.e);
 q.x[0]=0;double rem=q.r;q.r=0;double h=q.mag();
 if(!(up(h+rem)<.25))__builtin_trap();
 s=T(sn,e);c=T(cs,e);T pow(1);
 double bnd=1;
 for(int k=1;k<=D;k++){
  pow=pow*q*T(1./k,1e-15/k);bnd=succ(times(bnd,h)/k);
  double t=sn;sn=cs;cs=-t;
  s=s+pow*T(sn,e);c=c+pow*T(cs,e);
 }
 double extra=plus(succ(times(bnd,h)/(D+1)),rem);s.r=up(s.r+extra);c.r=up(c.r+extra);
}
template<class A> struct V{A x,y,z;};
template<class A> V<A> operator+(V<A> a,V<A>b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
template<class A> V<A> operator*(V<A> a,A b){return {a.x*b,a.y*b,a.z*b};}
template<class A> V<A> cross(V<A>a,V<A>b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
template<class A> A dot(V<A>a,V<A>b){return a.x*b.x+a.y*b.y+a.z*b.z;}
template<class A> V<A> diag(V<A>a,V<A>b){return {a.x*b.x,a.y*b.y,a.z*b.z};}
template<class A> V<A> rot(V<A>p,A s,A c,int j){
 A x=p.x*c+p.y*s,y=p.y*c-p.x*s;
 if(j==0||j==3)return {x,p.z,y*(-1.)};
 if(j==4)return {x,p.z*(-1.),y};
 return {x,y,p.z};
}
V<I> ball(V<T> a){return {I(a.x),I(a.y),I(a.z)};}
const double aa[]={0,-.425,-.3922,0,0,0}, dd[]={.1625,0,0,.1333,.0997,.0996};
const double body[][7]={{3.761,0,-.02561,.00193,.115,.13,.115},{8.058,.2125,0,.11336,.425,.105,.105},{2.846,.15,0,.0265,.3922,.085,.085},{1.37,0,-.0018,.01634,.09,.12,.09},{1.3,0,.0018,.01634,.085,.1,.085},{.365,0,0,-.001159,.075,.075,.045},{.9,0,0,.065,.11,.085,.13},{1,0,0,.17,.06,.06,.06}};
T lit(double x){return T(x,up(abs(x)*1e-15));}
template<class A> V<A> operator-(V<A>a,V<A>b){return {a.x-b.x,a.y-b.y,a.z-b.z};}

I L(double x){return I(x,up(1e-15*abs(x)));}
void trig(I q,I&s,I&c){if(!(q.mag()<32))__builtin_trap();base_trig(q.z,s,c);s.e=plus(s.e,q.e);c.e=plus(c.e,q.e);}
struct AD{
 I z,d[12]{};
 AD(I a=I()):z(a){} AD(double x):z(x){}
};
AD operator+(const AD&a,const AD&b){AD c(a.z+b.z);for(int j=0;j<12;j++)c.d[j]=a.d[j]+b.d[j];return c;}
AD operator-(const AD&a,const AD&b){AD c(a.z-b.z);for(int j=0;j<12;j++)c.d[j]=a.d[j]-b.d[j];return c;}
AD operator*(const AD&a,const AD&b){AD c(a.z*b.z);for(int j=0;j<12;j++)c.d[j]=a.d[j]*b.z+a.z*b.d[j];return c;}
void trig(const AD&q,AD&s,AD&c){
 trig(q.z,s.z,c.z);
 for(int i=0;i<12;i++){s.d[i]=q.d[i]*c.z;c.d[i]=q.d[i]*s.z*(-1.);}
}
template<class X>X num(double a){return X(L(a));}
template<>T num<T>(double a){return lit(a);}
template<class X>X widened(double x,double r){return X(I(x,up(r+abs(x)*4e-16)));}
template<>T widened<T>(double x,double r){return T(x,up(r+abs(x)*4e-16));}
// Scalar tanh center via exp(-2 |x|/1024), with outward exp series and 10 squarings.
I thpoint(double x){
 if(!(abs(x)<120.))__builtin_trap();
 I u=I(-abs(x))*I(1./512),p=1.,e=1.;
 for(int i=1;i<=15;i++){p=p*u*L(1./i);e=e+p;}
 e.e=plus(e.e,2e-22);
 for(int i=0;i<10;i++)e=e*e;
 I d=I(1)+e;
 if(!(d.z-d.e>.9))__builtin_trap();
 I inv=I(1./d.z,up(2*d.e+1e-15));
 return I(x<0?-1.:1.)*(I(1)-e)*inv;
}
I th(I x){I a=thpoint(x.z);a.e=plus(a.e,x.e);return a;}
AD th(AD x){AD r(th(x.z));for(int j=0;j<12;j++)r.d[j]=(I(1)-r.z*r.z)*x.d[j];return r;}
T th(T x){
 I a[7]{};a[0]=thpoint(x.x[0]);x.x[0]=0;
 T res(a[0].z,a[0].e),p=1.;
 for(int k=0;k<6;k++){
    I b=double(!k);for(int j=0;j<=k;j++)b=b-a[j]*a[k-j];
    a[k+1]=b*L(1./(k+1));p=p*x;res=res+p*T(a[k+1].z,a[k+1].e);
 }
 double v=1;for(int i=0;i<7;i++)v=times(v,x.mag());
 res.r=plus(res.r,v);return res;
}
template<>double num<double>(double a){return a;}
template<>double widened<double>(double a,double){return a;}
void trig(double x,double&s,double&c){
 double w=-x*x,a=x,b=1;s=a;c=b;
 for(int i=2;i<=32;i+=2){b*=w/(i*(i-1));a*=w/(i*(i+1));c+=b;s+=a;}
}
double th(double x){
 double a=-abs(x)/512.,y=1.,z=1.;
 for(int i=1;i<=14;i++){z*=a/i;y+=z;}
 for(int i=1;i<=10;i++)y*=y;
 return (x>0?1.:-1.)*(1-y)/(1+y);
}
struct Model{ double mass;
 const double *signal=nullptr;
 int useK=0;double kp=0,kv=0,cc=0,act=0;double extra5=0,curve[6]{},initial_v[6]{};double fr=0,amp=0;int kick=0,until=0;

 double data[13]{},wrong[4]{}; // center, unit central inertia, gain
 double ct=0,dg=0;bool lowerOnly=false;
 template<class X> V<X> inertia(V<X> v){
   X Q[6];for(int l=0;l<6;l++)Q[l]=widened<X>(data[3+l],1e-17);
   return {Q[0]*v.x+Q[3]*v.y+Q[4]*v.z,Q[3]*v.x+Q[1]*v.y+Q[5]*v.z,Q[4]*v.x+Q[5]*v.y+Q[2]*v.z};
 }
 double anchor=0,beta=.16,pre=0,boost=0; int sw=10; bool adapt=false; double dm=0,dc=0; int failure=0;double offset[3]{};


template<class X>void dyn(X*q,X*v,X*acc,double m,X*r,bool gravity=true,bool loaded=false,I (*reg)[10]=nullptr){
 V<X> w{},dw{},a{0,0,num<X>(gravity?9.81:0)},W[6]{},U[6]{};
 for(int i=0;i<6;i++)r[i]=X(0.);
 for(int j=0;j<6;j++){
  X s,c;trig(q[j],s,c);
  V<X> h{num<X>(aa[j]),0,0};
  if(j==0||j==3)h.y=num<X>(dd[j]);else if(j==4)h.y=num<X>(-dd[j]);else h.z=num<X>(dd[j]);
  V<X> z{0,0,v[j]},alpha{0,0,acc[j]};
  dw=rot(dw+alpha+cross(w,z),s,c,j);w=rot(w+z,s,c,j);
  a=rot(a,s,c,j)+cross(dw,h)+cross(w,cross(w,h));
  W[j].z=1.;
  for(int l=0;l<=j;l++){W[l]=rot(W[l],s,c,j);U[l]=rot(U[l],s,c,j)+cross(W[l],h);}
  for(int k=j;k<=(j==5?7:j);k++){
   auto b=body[k];X M=(k==7&&loaded?widened<X>(m,dm):num<X>(k==7?m:b[0])),x=num<X>(b[4]),y=num<X>(b[5]),zz=num<X>(b[6]),d=M*num<X>(1./12);
   V<X> g{num<X>(b[1]),num<X>(b[2]),num<X>(b[3])};
   if(k==7&&loaded)g=V<X>{widened<X>(data[0],dc),widened<X>(data[1],dc),widened<X>(data[2],dc)};
   if(k==7&&!loaded&&m==1.)g=V<X>{num<X>(.0015),num<X>(-.001),num<X>(.172)};
   V<X> J{(y*y+zz*zz)*d,(x*x+zz*zz)*d,(x*x+y*y)*d};
   if(k==7&&!loaded&&m==1.&&adapt){
    M=num<X>(anchor);
    g=V<X>{num<X>(offset[0]),num<X>(offset[1]),num<X>(offset[2])};
   }
   auto ac=a+cross(dw,g)+cross(w,cross(w,g));
   auto f=ac*M;
   if constexpr(__is_same(X,I)){
    if(k==7&&reg){
     V<I> E[3]={{1,0,0},{0,1,0},{0,0,1}};
     // Six components of the second moment S about P. I=tr(S)I-S.
     V<I> active[6];
     for(int l=0;l<6;l++){
      int a1[]={0,1,2,0,0,1},a2[]={0,1,2,1,2,2};
      auto moment=[&](V<I> x){
        int p=a1[l],q=a2[l];
        if(p==q)return x-E[p]*dot(E[p],x);
        return (E[p]*dot(E[q],x)+E[q]*dot(E[p],x))*I(-1.);
      };
      active[l]=moment(dw)+cross(w,moment(w));
     }
     for(int i=0;i<6;i++){
      for(int l=0;l<6;l++)reg[i][4+l]=dot(W[i],active[l]);
      auto p=U[i]+cross(W[i],g);
      reg[i][0]=dot(p,ac)+dot(W[i],inertia(dw)+cross(w,inertia(w)));
      for(int t=0;t<3;t++)reg[i][t+1]=dot(p,cross(dw,E[t])+cross(w,cross(w,E[t])))+dot(W[i],cross(E[t],ac));
     }
    }
   }
   auto tau=diag(J,dw)+cross(w,diag(J,w));
   if(k==7&&(loaded||(m==1.&&adapt)))tau=(inertia(dw)+cross(w,inertia(w)))*M;
   for(int i=0;i<=j;i++)r[i]=r[i]+dot(U[i]+cross(W[i],g),f)+dot(W[i],tau);
  }
 }
 if(gravity&&loaded&&fr!=0){
    for(int i=0;i<6;i++)r[i]=r[i]+num<X>(fr)*num<X>(i<3?1.:i<5?.09:.01)*(num<X>(.34)*v[i]+num<X>(.18)*th(num<X>(35.)*v[i]));
 }
}
};
// Nominal frozen acceleration coordinates, internal three-tick torque model, direct release.
struct Sim263 {
 Model plant,nom;
 typedef double Vec[6]; typedef double Mat6[6][6];
 Vec loV{},hiV{},loA{},hiA{},cHist[5]{},rawV{},g{},tau{},q{},v{},qr{},old{},filter{},bias{},vinit{},vref{},xref{},gap{},vstart{};
 Vec early{},raw[24]{},trend{},resid[24]{},flip{},prior{},model{},buf[220]{},bavg{},vn{},oldq{};
 Mat6 M{},L{};
 double mh=0; int T=0,resets=0;
 double hist[5][6]{},recent[12][6]{};
 static void inertia(Model &p,double *x,Mat6 &m,Mat6 &l){
   Vec a{},z{},b{};
   for(int j=0;j<6;j++){
      a[j]=1;p.dyn(x,z,a,p.mass,b,false,true);a[j]=0;
      for(int i=0;i<6;i++){m[i][j]=b[i];l[i][j]=double(i==j);}
   }
   Mat6 t;for(int i=0;i<6;i++)for(int j=0;j<6;j++)t[i][j]=m[i][j];
   for(int i=0;i<6;i++){
      double d=t[i][i];
      for(int j=0;j<6;j++){t[i][j]/=d;l[i][j]/=d;}
      for(int k=0;k<6;k++)if(k!=i){
         double w=t[k][i];for(int j=0;j<6;j++){l[k][j]-=w*l[i][j];t[k][j]-=w*t[i][j];}
      }
   }
 }
 static double row(Mat6 &m,int i,double *x){
   double a=0;for(int j=0;j<6;j++)a+=m[i][j]*x[j];return a;
 }
 void accel(double *x,double *w,double *dist,double *a){
    Mat6 m,l;inertia(plant,x,m,l);Vec z{},b{};
    plant.dyn(x,w,z,plant.mass,b,true,true);
    for(int i=0;i<6;i++)b[i]=tau[i]+dist[i]-b[i];
    for(int i=0;i<6;i++)a[i]=row(l,i,b);
 }
 void step(double *dist,double dt,int rk){
    Vec x{},w{},a{},b{},c{},d{};
    accel(q,v,dist,a);
    for(int i=0;i<6;i++){x[i]=q[i]+.5*dt*v[i];w[i]=v[i]+.5*dt*a[i];}
    accel(x,w,dist,b);
    if(rk==2){
       for(int i=0;i<6;i++){q[i]+=dt*w[i];v[i]+=dt*b[i];}
       return;
    }
    for(int i=0;i<6;i++){x[i]=q[i]+.5*dt*w[i];w[i]=v[i]+.5*dt*b[i];}
    accel(x,w,dist,c);
    for(int i=0;i<6;i++){x[i]=q[i]+dt*w[i];w[i]=v[i]+dt*c[i];}
    accel(x,w,dist,d);
    for(int i=0;i<6;i++){q[i]+=dt*(v[i]+dt*(a[i]+b[i]+c[i])/6);v[i]+=dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;}
 }
 void run(double*f,double*u,double*par,double*table,double*out,int n,int rk,int sub){
   plant.fr=nom.fr=.6;plant.mass=f[0];
   for(int i=0;i<9;i++){plant.data[i]=f[48+i];nom.data[i]=f[150+i];}
   for(int i=0;i<6;i++){
      q[i]=f[5+i];v[i]=f[11+i];tau[i]=f[160+i];qr[i]=f[17+i]-(i?0:par[0]*1e-6);
      for(int j=1;j<=4;j++)hist[5-j][i]=f[160+6*j+i];
   }
   double rho=f[140];
   for(int k=0;k<n;k++,u+=19,out+=40){
      Vec yn{},vel{},cmd{},a{},zw{},dv{};
      for(int i=0;i<6;i++){
         yn[i]=q[i]+u[i]+(i==0?f[125]:0);
         vel[i]=v[i]+u[i+6];cmd[i]=f[130+i];
         rawV[i]=vel[i];if(!k){vinit[i]=vel[i];model[i]=tau[i];}
         out[i]=q[i]-f[17+i];out[i+6]=v[i];out[i+12]=tau[i];
         if(abs(v[i])>3.14159265||abs(q[i])>(i==2?3.14159265:6.2831853)){out[39]=-1;return;}
      }
      auto start=ticks();
      if(k==10){
         double y=(vel[1]-vinit[1])*1e6,lo=2000,hi=0;
         for(int j=0;j<80;j++)if(y>=table[3*j+1]&&y<=table[3*j+2]){lo=min(lo,table[3*j]);hi=max(hi,table[3*j]);}
         if(f[197]>0){
    double best=1e60;for(int i=0;i<=80;i++){double e=abs(y-table[240+i]);if(e<best){best=e;lo=hi=600+10*i;}}
   }
   if(lo>hi){out[39]=-2;return;}
         mh=f[197]==2?f[0]:clamp(.0005*(hi+lo)+f[193],.6,1.4);
         nom.mass=mh;inertia(nom,qr,M,L);nom.dyn(qr,zw,zw,mh,g,true,true);
         double ma=max(.6,mh-.105),mb=min(1.4,mh+.105);
         Vec ga{},gb{};
         for(int j=0;j<3;j++)nom.data[j]=f[150+j]+(j==1?.001:-.001);
         nom.dyn(qr,zw,zw,ma,ga,true,true);
         for(int j=0;j<3;j++)nom.data[j]=f[150+j]+(j==1?-.001:.001);
         nom.dyn(qr,zw,zw,mb,gb,true,true);
         for(int i=0;i<6;i++)g[i]+=par[85]*(.5*(ga[i]+gb[i])-g[i]);
      }
      if(k>=12){
         for(int i=0;i<6;i++)dv[i]=model[i]-g[i];
         Vec pred{};
         bool tail=k>=par[6];
         if(tail)for(int i=0;i<6;i++) {
            pred[i]=rho/(1-rho)*dv[i];
            for(int t=1;t<=3;t++)pred[i]+=hist[(k+5-t)%5][i]-g[i];
         }
         // quartic reference plus observer, no load oracle
         double h=.001,t=h*(k-12),end=par[1]*h,tf=min(1.,t/end),p=min(1.,(t+par[9]*h)/end);
         for(int i=0;i<6;i++){
            if(k>=par[45]){
              int j=i==5?1:0;
              if(k>par[45])early[i]+=h*(row(L,i,dv)+bias[i]);
              double r=vel[i]-early[i];raw[k%24][i]=r;
              double lower=r,upper=r;
              for(int l=1;l<int(par[46+j])&&k-l>=par[45];l++){
                 double t0=raw[(k+24-l)%24][i],drift=par[48+j]*l*1.e-6;
                 lower=min(lower,t0+drift);upper=max(upper,t0-drift);
              }
              double width=upper-lower;
              double adjust=clamp(r-.5*(lower+upper),-.00010,.00010);
              double factor=clamp((width-par[50]*1.e-6)/.00004,0.,1.)*clamp((.00035-width)/.00012,0.,1.);
              vel[i]-=adjust*factor*par[51+j]*clamp((par[53]-k)/10.,0.,1.);
            }
            if(k==12){gap[i]=qr[i]-yn[i];vstart[i]=vel[i];filter[i]=yn[i];}
            else filter[i]+=h*(vel[i]+old[i])*.5+par[10]*(yn[i]-filter[i]-h*(vel[i]+old[i])*.5);
            double c=gap[i]/end;
            double vr=(1-tf)*((1-3*tf)*vstart[i]+6*tf*c);
            double xr=qr[i]-gap[i]*(1-tf)*(1-tf)*(1+2*tf)+end*tf*(1-tf)*(1-tf)*vstart[i];
            double ar=p<1?((6*p-4)*vstart[i]+6*(1-2*p)*c)/end:0;
            double correction=(3*c-vstart[i])*par[18];
            xr+=end*correction*tf*tf*(1-tf)*(1-tf);
            vr+=2*correction*tf*(1-tf)*(1-2*tf);
            if(p<1)ar+=correction*(2-12*p+12*p*p)/end;
            int id=i==5?12:0;
            double beta=tail?par[5+id]:par[4],kv=tail?par[7+id]:par[2],kp=tail?par[8+id]:par[3];
            bias[i]+=(k==12?par[11]:par[4])*((vel[i]-old[i])/h-row(L,i,dv)-bias[i]);
            int len=int(par[5+id]);
            if(k>=par[15])vn[i]+=par[16]*(.5*(vel[i]+old[i])-(yn[i]-oldq[i])/h-vn[i]);
            oldq[i]=yn[i];
            if(k>=par[15]){
            int count=int(k-par[15])+1;
            bavg[i]+=(bias[i]-(count<=len?bavg[i]:buf[k%len][i]))/min(len,count);
            buf[k%len][i]=bias[i];}
            double bc=tail?bavg[i]:bias[i];
            a[i]=ar+kp*(xr-filter[i])+kv*(vr-vel[i]+(tail?vn[i]:0.))-bc;
            if(tail){
               double predv=.001*(row(L,i,pred)+(3.+rho/(1-rho))*bc);
               double z=vel[i]-vn[i]+par[12+(i==5)]*predv;
               double width=par[23+(i==5)]*1.e-6;
               double high=par[25+(i==5)];
               a[i]-=kv*par[12+(i==5)]*predv+(high-kv)*(z-clamp(z,-width,width));
               double penalty=par[21+(i==5)];
               Vec last{};
               for(int j=0;j<6;j++)last[j]=hist[(k+4)%5][j]-g[j];
               double previous=row(L,i,last);
               // Midrange of sensor velocity after subtracting integrated nominal acceleration.
               // Only modify commands above a strictly positive span, preserving the small-signal loop.
               if(k>par[6])trend[i]+=h*(row(L,i,dv)+bc);
               double r=vel[i]-trend[i];
               resid[k%24][i]=r;
               int jj=i==5?1:0;
               double lo=r,hi=r;
               for(int jj0=1;jj0<int(par[35+jj])&&k-jj0>=par[6];jj0++){
                  double t0=resid[(k-jj0)%24][i],drift=par[37+jj]*jj0*1.e-6;
                  lo=min(lo,t0+drift);hi=max(hi,t0-drift);
               }
               double err=r-.5*(lo+hi);
               double low=par[39+jj]*1e-6;
               double trim=clamp((hi-lo-low)/.00004,0.,1.)*par[41+jj]*clamp(err,-.00010,.00010);
               a[i]+=high*trim;
               a[i]=(a[i]+penalty*previous)/(1+penalty);
               {
                   double variation=0;
                   for(int r=2;r<=12;r++){
                      for(int j=0;j<6;j++)last[j]=recent[(k+12-r)%12][j]-g[j];
                      variation=max(variation,abs(row(L,i,last)-previous));
                   }
                   double weight=clamp(2-variation/par[27],0.,1.);
                   double delta=(vel[i]-old[i])*1e6;
                   double event=(1-par[43+jj])*clamp((abs(delta)-65.)/85.,0.,1.)*weight;
                   flip[i]=clamp(par[32]*flip[i]+event*delta,-180.,180.);
                   a[i]+=flip[i]*1e-6*high*par[33+(i==5)]/(1+penalty);
                   double excess=a[i]-previous;
                   double width=i==5?par[28]:par[29];
                   a[i]-=weight*(excess-clamp(excess,-width,width));
                   double v2=i==5?par[30]:par[31];
                   excess=a[i]-previous;
                   a[i]-=(1.-weight)*prior[i]*(excess-clamp(excess,-v2,v2));
                   prior[i]=weight;
                   if(k>=par[54]){
                      double cap=par[55+jj]+max(0.,par[57]-k)*par[58+jj];
                      a[i]=clamp(a[i]+bc,-cap,cap)-bc;
                   }
               }
            }
            out[24+i]=bc;out[30+i]=a[i];
         }
         
         if(k>=int(par[60])){
           // Acceleration coordinates. loA/hiA are bounds on lag-g in L coordinates.
           // The unmodelled acceleration budget is a design assumption, audited separately.
           Vec bLo{},bHi{},bLagL{},bLagH{},left{},right{},ideal{},init{},lim{},width{},last{},futureLo{},futureHi{};
           for(int i=0;i<6;i++){
             int j=i==5;
             if(k==int(par[60])){
               double lag=row(L,i,dv);
               loA[i]=hiA[i]=lag;
               for(int t=1;t<=4;t++){
                  Vec oldcmd{};
                  for(int b=0;b<6;b++)oldcmd[b]=hist[(k+5-t)%5][b]-g[b];
                  double x=row(L,i,oldcmd);cHist[(k+5-t)%5][i]=x;
                  loA[i]=min(loA[i],x);hiA[i]=max(hiA[i],x);
               }
               loV[i]=rawV[i]-.0001;hiV[i]=rawV[i]+.0001;
             }
             double bc=out[24+i],low=rawV[i]-.0001,high=rawV[i]+.0001;
             loV[i]=max(loV[i],low);hiV[i]=min(hiV[i],high);
             if(loV[i]>hiV[i]){loV[i]=low;hiV[i]=high;resets++;}
             double av=par[61+j];
             double measured=rawV[i]-.5*(loV[i]+hiV[i]);double vl=loV[i],vh=hiV[i],al=loA[i],ah=hiA[i];
             // Propagate 4 future samples using a nominal zero net increment after release.
             for(int t=0;t<4;t++){
                double l=1e5,r=-1e5;
                for(int d=2;d<=4;d++){
                   double x=t>=d?-bc:cHist[(k+5+t-d)%5][i];
                   l=min(l,x);r=max(r,x);
                }
                al=rho*al+(1-rho)*l;ah=rho*ah+(1-rho)*r;
                vl+=.001*(al+bc-av);vh+=.001*(ah+bc+av);
                if(t==1){bLo[i]=vl;bHi[i]=vh;bLagL[i]=al+bc;bLagH[i]=ah+bc;}
                if(!t){loA[i]=al;hiA[i]=ah;loV[i]=vl;hiV[i]=vh;}
             }
             // velocity after 5 ticks with a zero net candidate. Candidate gain in [0.736, 2.65] ms.
             futureLo[i]=vl+.001*(rho*(al+bc)-av);
             futureHi[i]=vh+.001*(rho*(ah+bc)+av);
             double pred=.5*(futureLo[i]+futureHi[i]);
             double delta=par[63+j]*(measured) - par[65+j]*vn[i];
             last[i]=cHist[(k+4)%5][i]+bc;
             lim[i]=par[67+j];width[i]=par[69+j];
             ideal[i]=clamp(-par[71+j]*(pred+delta)+par[73+j]*(qr[i]-filter[i]),-lim[i],lim[i]);
             ideal[i]=last[i]+clamp(ideal[i]-last[i],-width[i],width[i]);
             init[i]=a[i]+bc;
           }
           // Joint minimax along a segment, five candidate gains shared across the six axes.
           double best=1e10,alpha=0,normb=0;
           for(int i=0;i<6;i++)normb+=out[24+i]*out[24+i];
           double qweight=clamp(normb/par[80],0.,1.);
           Vec leftEnd{},rightEnd{};
           for(int i=0;i<6;i++){
              int j=i==5;
              leftEnd[i]=(1-qweight)*par[78+j]+qweight*par[83+j];
              rightEnd[i]=(1-qweight)*par[76+j]+qweight*par[81+j];
           }
           for(int j=0;j<=4;j++){
              double cost=0.,alpha0=.25*j;
              for(int i=0;i<6;i++){
                 double w=(1-alpha0)*leftEnd[i]+alpha0*rightEnd[i];
                 double x=init[i]+w*(ideal[i]-init[i]);
                 // Conditional envelope of actual release when the proposed command is held.
                 double prev=last[i],prev2=cHist[(k+3)%5][i]+out[24+i];
                 double l2=min(x,min(prev,prev2)),u2=max(x,max(prev,prev2));
                 double l3=min(x,prev),u3=max(x,prev);
                 double al=rho*bLagL[i]+(1-rho)*l2,ah=rho*bLagH[i]+(1-rho)*u2;
                 double a3=rho*al+(1-rho)*l3,b3=rho*ah+(1-rho)*u3;
                 double a4=rho*a3+(1-rho)*x,b4=rho*b3+(1-rho)*x;
                 double av=par[61+(i==5)],tail=par[86+(i==5)];
                 double l=bLo[i]+.001*(al+a3+a4-3*av);
                 double r=bHi[i]+.001*(ah+b3+b4+3*av);
                 double e=max(abs(l),abs(r));
                 // Charge the remaining actuator impulse after the current command is repeated.
                 double hcost=max(abs(l+.001*tail*a4),abs(r+.001*tail*b4));
                 e=max(e,hcost);
                 double dx=.001*(x-last[i]);cost+=e*e+par[75]*dx*dx;
              }
              if(cost<best){best=cost;alpha=alpha0;}
           }
           for(int i=0;i<6;i++){
              double w=(1-alpha)*leftEnd[i]+alpha*rightEnd[i];
              a[i]+=w*(ideal[i]-init[i]);out[30+i]=a[i];
           }
         }
         for(int i=0;i<6;i++){double r=i<3?146:24;cmd[i]=clamp(g[i]+row(M,i,a),-r,r);}
      }
      
      if(k>=int(par[60])){
          Vec x{};for(int i=0;i<6;i++)x[i]=cmd[i]-g[i];
          for(int i=0;i<6;i++)cHist[k%5][i]=row(L,i,x);
      }
      out[36]=k>=153?0:(k==152?resets:mh);out[37]=-1.;out[38]=0.;
      for(int i=0;i<6;i++){
         recent[k%12][i]=cmd[i];old[i]=vel[i];hist[k%5][i]=cmd[i];out[18+i]=cmd[i];
         model[i]=rho*model[i]+(1-rho)*hist[(k+5-int(par[14]))%5][i];
         tau[i]=rho*tau[i]+(1-rho)*hist[(k+5-int(u[18]))%5][i];
      }
      out[24]=double(ticks()-start);
      for(int j=0;j<sub;j++){
        step(u+12,.001/sub,rk);
        for(int i=0;i<6;i++)if(abs(v[i])>3.14159265||abs(q[i])>(i==2?3.14159265:6.2831853)){out[39]=-1;return;}
        double d=0,vv=0;
        for(int i=0;i<6;i++){d+=(q[i]-f[17+i])*(q[i]-f[17+i]);vv+=v[i]*v[i];}
        if(k>=153){
          out[36]=max(out[36],vv*1.e9);
          out[39]=max(out[39],d*1.e6);
        }
        out[37]=max(out[37],q[0]-f[17]);out[38]=max(out[38],max(d*1e6,vv*4e6));
      }
   }
 }
};
extern "C" __declspec(dllexport) void simulate263(double*f,double*u,double*par,double*tab,double*out,int n,int rk,int sub){
 Sim263 r{};r.run(f,u,par,tab,out,n,rk,sub);
}

extern "C" __declspec(dllexport) void preload(double*f,double*t){
 Model m{};m.fr=.6;for(int j=0;j<9;j++)m.data[j]=f[48+j];
 double a[6];for(int i=0;i<6;i++)a[i]=-20*f[11+i];
 m.dyn(f+5,f+11,a,1.,t,true,true);}
