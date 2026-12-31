// Matched-window sensitivity check. Generalise the 1 km area and geodesic
// conventions to arbitrary GLCLU window widths, without changing source maps.
#include <Rcpp.h>
#include <geodesic.h>
#include <cmath>
#include <algorithm>
#include <vector>
using namespace Rcpp;

namespace {
constexpr double a=6378137., f=1/298.257223563, e2=f*(2-f);
constexpr double rad=3.14159265358979323846/180, d=.00025;
double strip(double lat) {
  const double s=std::sin(lat*rad);
  return a*a*(1-e2)*rad*d*.5*(s/(1-e2*s*s)+std::atanh(std::sqrt(e2)*s)/std::sqrt(e2));
}
double dx(double lat) {
  double s=std::sin(lat*rad);
  return a*rad*d*std::cos(lat*rad)/std::sqrt(1-e2*s*s);
}
struct Segment { int left,right,id; };
using Row=std::vector<Segment>;
struct Band {
  double top,one,inner;
  std::vector<double> ns,ew,lat;
  Band(double t,int h,geod_geodesic& g):top(t),ns(h),ew(h),lat(h) {
    one=strip(t)-strip(t-h*d);
    inner=strip(t-d)-strip(t-(h-1)*d);
    for(int y=0;y<h;++y) {
      double z=t-y*d;
      geod_inverse(&g,z,0,z-d,0,&ns[y],nullptr,nullptr);
      ew[y]=dx(z);
      lat[y]=z-.5*d;
    }
  }
};

// Forest runs on the same row share a latitude. For any two runs in
// different patches it suffices to test the closest pair of columns.
// The north-south separation alone is at least 27.6 m per native row.
double mean_dist(const std::vector<Row>& runs,const Band& b,int np,geod_geodesic& g) {
  if(np<2) return NA_REAL;
  std::vector<double> best(np+1,1e10);
  const int h=runs.size();
  for(int y=0;y<h;++y) for(const auto& p:runs[y]) {
    for(int j=0;j<h && 27.6*j<best[p.id];++j) {
      for(int v=y-j; v<=y+j;v+=std::max(1,2*j)) {
        if(v<0 || v>=h) continue;
        const Row& row=runs[v];
        // A lower bound on horizontal separation comes from the 3D chord
        // projected onto the equatorial plane. 0.999 covers the sub-degree arc.
        const double lower=.999*std::min(dx(b.lat[y]),dx(b.lat[v]));
        int l=p.left-std::min(2000.,best[p.id]/lower+1);
        auto it=std::lower_bound(row.begin(),row.end(),l,
            [](const Segment& s,int x){return s.right<x;});
        for(;it!=row.end();++it) {
          if((it->left-p.right)*lower>=best[p.id]) break;
          if(it->id==p.id) continue;
          int diff=std::max(0,std::max(it->left-p.right,p.left-it->right));
          if(diff*lower>=best[p.id]) continue;
          double distance;
          geod_inverse(&g,b.lat[y],0,b.lat[v],diff*d,&distance,nullptr,nullptr);
          best[p.id]=std::min(best[p.id],distance);
          best[it->id]=std::min(best[it->id],distance);
        }
      }
    }
  }
  double sum=0;
  for(int i=1;i<=np;++i) {
    if(best[i]>=1e10) stop("No second patch found");
    sum+=best[i];
  }
  return sum/np;
}
}

// [[Rcpp::export]]
NumericMatrix paired_reference(RawVector z,IntegerVector xb,IntegerVector yb,double north) {
  int rows=yb.size()-1,cols=xb.size()-1,stride=xb[cols];
  if (stride*yb[rows]!=z.size()) stop("Invalid strip dimensions");
  geod_geodesic g; geod_init(&g,a,f);
  NumericMatrix out(rows*cols,6);
  std::fill(out.begin(),out.end(),NA_REAL);
  colnames(out)=CharacterVector::create("cover","np","tca","mpa","ed","enn");
  for(int r=0;r<rows;++r) {
    checkUserInterrupt();
    int h=yb[r+1]-yb[r];
    Band b(north-d*yb[r],h,g);
    for(int c=0;c<cols;++c) {
      int w=xb[c+1]-xb[c], pitch=w+2,n=0,np=0,core=0,i=r*cols+c;
      std::vector<int> labels(pitch*(h+2),0),stack;
      for(int y=0;y<h;++y) for(int x=0;x<w;++x)
        if(z[(yb[r]+y)*stride+xb[c]+x]) { ++n; labels[(y+1)*pitch+x+1]=-1; }
      if(n==0) continue;
      int offsets[]={-pitch-1,-pitch,-pitch+1,-1,1,pitch-1,pitch,pitch+1};
      for(int t=pitch;t<pitch*(h+1);++t) if(labels[t]==-1) {
        labels[t]=++np;
        stack.push_back(t);
        while(!stack.empty()) {
          int cur=stack.back(); stack.pop_back();
          for(int off:offsets) if(labels[cur+off]==-1) {
            labels[cur+off]=np; stack.push_back(cur+off);
          }
        }
      }
      double length=0;
      std::vector<Row> runs(h);
      for(int y=0;y<h;++y) {
        int nx=0,ny=0;
        for(int x=0;x<w;++x) {
          int t=(y+1)*pitch+x+1, id=labels[t];
          nx+=x>0 && bool(id)!=bool(labels[t-1]);
          ny+=y>0 && bool(id)!=bool(labels[t-pitch]);
          if(!id) continue;
          if(labels[t-1]&&labels[t+1]&&labels[t-pitch]&&labels[t+pitch]) ++core;
          if(!labels[t-1]) runs[y].push_back({x,x,id});
          else runs[y].back().right=x;
        }
        length+=nx*b.ns[y]+ny*b.ew[y];
      }
      out(i,0)=double(n)/(w*h); out(i,1)=np;
      out(i,2)=core*(b.inner/(h-2))/1e6;
      out(i,3)=out(i,0)*w*b.one/np/1e6;
      out(i,4)=length*1e4/(w*b.one);
      out(i,5)=mean_dist(runs,b,np,g);
    }
  }
  return out;
}
