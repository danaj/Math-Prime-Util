#ifndef MPU_REAL_H
#define MPU_REAL_H

#include "ptypes.h"

extern LNV Ei(LNV x);
extern LNV Li(LNV x);
extern LNV li_minus_x_over_logx(LNV x, LNV logx);
extern LNV lnv_inverse_li(LNV x);
extern LNV lnv_riemann_zeta(LNV x);
extern LNV RiemannR(LNV x, LNV eps);
extern LNV lambertw(LNV k);
extern UV checked_inverse_li(UV x);
extern UV inverse_R(UV x);

extern LNV chebyshev_psi(UV n);
extern LNV chebyshev_theta(UV n);

#endif
