#include <Rcpp.h>
using namespace Rcpp;

// One integral per row gives the area of a pixel up to a constant factor.
// Never assign a zero to an absent fine cell, even where its parent exists.
// [[Rcpp::export]]
NumericVector parents(NumericVector v, NumericVector wt, int width, int factor) {
  int rows=wt.size(), w=width/factor;
  if (rows%factor || width%factor || v.size()!=rows*width) stop("Unaligned strip");
  NumericVector result(w*(rows/factor), NA_REAL);
  for (int i=0;i<rows;i+=factor) {
    for (int j=0;j<width;j+=factor) {
      double a=0, b=0;
      for(int r=i;r<i+factor;++r) {
        double s=0; int n=0;
        for(int col=j;col<j+factor;++col) {
          double value=v[r*width+col];
          if (!R_finite(value)) continue;
          if(value<0 || value>1) stop("Index is outside 0 to 1");
          s+=value; ++n;
        }
        a+=wt[r]*s; b+=wt[r]*n;
      }
      if(b>0) result[(i/factor)*w+j/factor]=a/b;
    }
  }
  return result;
}
