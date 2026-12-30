#include <RcppArmadillo.h>
#include <RcppParallel.h>
using namespace RcppParallel;
using namespace Rcpp;
using namespace arma;
using namespace std;

arma::vec Quantile(arma::vec x, arma::vec probs) {
  const size_t n=x.n_elem, np=probs.n_elem;
  if (n==0) return x;
  if (np==0) return probs;
  arma::vec index = (n-1.0)*probs, y=sort(x), x_hi(np), qs(np);
  arma::vec lo = arma::floor(index), hi = arma::ceil(index);

  for (size_t i=0; i<np; ++i) {
    qs[i] = y[lo[i]];
    x_hi[i] = y[hi[i]];
    if ((index[i]>lo[i]) && (x_hi[i] != qs[i])) {
      double h;
      h = index[i]-lo[i];
      qs[i] = (1.-h)*qs[i] + h*x_hi[i];
    }
  }
  return qs;
}

uvec findIntervalCpp(const arma::vec& x, const arma::vec& breaks) {
  const uword n = x.n_elem;
  const uword nb = breaks.n_elem;
  uvec out(n);
  if (nb == 0) {
    out.zeros();
    return out;
  }

  const double* b_begin = breaks.memptr();
  const double* b_end = b_begin + nb;
  for (uword k = 0; k < n; ++k) {
    const double* pos = std::upper_bound(b_begin, b_end, x[k]);
    std::size_t d = static_cast<std::size_t>(pos - b_begin);
    if (d == 0) {
      out[k] = 0;
    } else if (d >= nb) {
      out[k] = nb - 1;
    } else {
      out[k] = static_cast<uword>(d - 1);
    }
  }
  return out;
}

double BandwidthNrdCpp(arma::vec x){
    if (x.n_elem <= 1) return 1.0;
    arma::vec p = {0.25, 0.75};
    arma::vec r = Quantile(x, p);
    double h = (r[1] - r[0])/1.349;
    double w = pow(x.n_elem, -0.2);
    double s = sqrt(var(x));
    double bw_base = (h > 0.0) ? std::min(s, h) : s;
    double v = 4 * 1.06 * bw_base * w;
    if (!std::isfinite(v) || v <= 0.0) v = 1e-6;
    return (v);
}

arma::vec Kde2dWeightedCpp(const arma::mat& x,
                   const arma::rowvec& w,
                   const arma::mat& PhiX,
                   const arma::mat& PhiY,
                   const arma::vec& h,
                   const arma::uvec& indx,
                   const arma::uvec& indy
                   ){
    const uword n_grid = PhiX.n_rows;
    const uword n_cells = PhiX.n_cols;
    arma::vec res(n_cells, arma::fill::zeros);
    if (n_cells == 0 || n_grid == 0) return res;

    const double w_sum = arma::accu(w);
    if (!std::isfinite(w_sum) || w_sum <= 0.0) {
        return res;
    }

    arma::rowvec w_tilde = (w / w_sum) * static_cast<double>(n_cells);
    arma::mat u = PhiX;
    u.each_row() %= w_tilde;
    arma::mat day = PhiY;
    day.each_row() %= w_tilde;

    const double denom = static_cast<double>(n_grid) * static_cast<double>(n_cells) * h[0] * h[1];
    arma::mat z = (u * day.t()) / denom;

    for (uword k = 0; k < n_cells; ++k) {
        res[k] = z(indx[k], indy[k]);
    }
    return res;
}

arma::mat outergrid(const arma::vec& grid, const arma::vec& x){
    arma::mat ax(grid.n_elem, x.n_elem);
    for (uword c = 0; c < x.n_elem; ++c) {
        ax.col(c) = grid - x[c];
    }
    return ax;
}


struct CalWkde : public Worker{
  const arma::sp_mat& wt;
  const arma::mat& PhiX;
  const arma::mat& PhiY;
  const arma::vec& H;
  const arma::uvec& indx;
  const arma::uvec& indy;

  arma::mat& result;

  CalWkde(const arma::sp_mat& wt, const arma::mat& PhiX,
         const arma::mat& PhiY, const arma::vec& H, const arma::uvec& indx,
         const arma::uvec& indy, arma::mat& result)
  : wt(wt), PhiX(PhiX), PhiY(PhiY), H(H), indx(indx), indy(indy), result(result) { }

  void operator()(std::size_t begin, std::size_t end){
    const uword n_grid = PhiX.n_rows;
    const uword n_cells = PhiX.n_cols;
    const double denom = static_cast<double>(n_grid) * static_cast<double>(n_cells) * H[0] * H[1];

    for (uword i = begin; i < end; ++i){
        arma::sp_mat::const_col_iterator it = wt.begin_col(i);
        arma::sp_mat::const_col_iterator it_end = wt.end_col(i);
        const uword nnz = static_cast<uword>(std::distance(it, it_end));
        if (nnz == 0 || n_cells == 0 || n_grid == 0 || !std::isfinite(denom) || denom <= 0.0) {
            result.col(i).zeros();
            continue;
        }

        arma::uvec nz_idx(nnz);
        arma::rowvec w_nz(nnz);
        double w_sum = 0.0;
        for (uword c = 0; it != it_end; ++it, ++c) {
            nz_idx[c] = it.row();
            double val = (*it);
            w_nz[c] = val;
            w_sum += val;
        }

        if (!std::isfinite(w_sum) || w_sum <= 0.0) {
            result.col(i).zeros();
            continue;
        }

        arma::rowvec w_tilde = (w_nz / w_sum) * static_cast<double>(n_cells);
        arma::mat u = PhiX.cols(nz_idx);
        u.each_row() %= w_tilde;
        arma::mat day = PhiY.cols(nz_idx);
        day.each_row() %= w_tilde;

        arma::mat z = (u * day.t()) / denom;
        for (uword k = 0; k < n_cells; ++k) {
            result(k, i) = z(indx[k], indy[k]);
        }
    }
  }
};


//' Two-Dimensional Weighted Kernel Density Estimation And Mapping the Result To Original Dimension
//' @param x The 2-D coordinate matrix
//' @param w The weighted sparse matrix, the number columns the same than the number rows than x.
//' @param l The limits of the rectangle covered by the grid as c(xl, xu, yl, yu)
//' @param h The vector of bandwidths for x and y directions, defaults to normal reference bandwidth
//' (see bandwidth.nrd), A scalar value will be taken to apply to both directions (see ks::hpi).
//' @param adjust numeric value to adjust to bandwidth, default is 1.
//' @param n number of grid points in the two directions, default is 400.
// [[Rcpp::export]]
arma::mat CalWkdeCpp(arma::mat& x, arma::sp_mat& w, arma::vec& l, Nullable<NumericVector> h, 
        double adjust = 1.0, int n = 400) {

  const uword n_cells = x.n_rows;
  const uword n_feats = w.n_rows;
  arma::mat result(n_cells, n_feats, arma::fill::zeros);
  if (n_cells == 0 || n_feats == 0 || n <= 0) {
    return result;
  }

  arma::vec gx = arma::linspace(l[0], l[1], n);
  arma::vec gy = arma::linspace(l[2], l[3], n);

  arma::vec H(x.n_cols);
  if (h.isNull()){
    for (uword j = 0; j < x.n_cols; ++j){
       H[j] = BandwidthNrdCpp(x.col(j)) / 4.0 * adjust;
    }
  }else{
    arma::vec h_in = as<arma::vec>(h);
    if (h_in.n_elem == 1 && x.n_cols > 1) {
      H.fill(h_in[0]);
    } else {
      H = h_in;
    }
  }
  for (uword j = 0; j < H.n_elem; ++j) {
    if (!std::isfinite(H[j]) || H[j] <= 0.0) {
      H[j] = 1e-6;
    }
  }

  // Mapping to original coords
  arma::uvec indx = findIntervalCpp(x.col(0), gx);
  arma::uvec indy = findIntervalCpp(x.col(1), gy);

  // Precompute 1D Gaussian kernel matrices once across all features
  arma::mat PhiX = arma::normpdf(outergrid(gx, x.col(0)) / H[0]);
  arma::mat PhiY = arma::normpdf(outergrid(gy, x.col(1)) / H[1]);

  // Transpose sparse feature-by-cell CSC matrix once so each thread iterates
  // over non-zero cells of feature i in O(nnz_i) using standard CSC iterators
  arma::sp_mat wt = w.t();

  CalWkde calWkde(wt, PhiX, PhiY, H, indx, indy, result);
  parallelFor(0, n_feats, calWkde);

  return result;
}
