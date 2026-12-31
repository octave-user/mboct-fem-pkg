## Copyright (C) 2026(-2026) Reinhard <octave-user@a1.net>
##
## This program is free software; you can redistribute it and/or modify
## it under the terms of the GNU General Public License as published by
## the Free Software Foundation; either version 3 of the License, or
## (at your option) any later version.
##
## This program is distributed in the hope that it will be useful,
## but WITHOUT ANY WARRANTY; without even the implied warranty of
## MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
## GNU General Public License for more details.
##
## You should have received a copy of the GNU General Public License
## along with this program; If not, see <http://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftypefn {Function File} [@var{Phir}, @var{Phil}, @var{lambda}] = fem_sol_eigsd2(@var{K}, @var{D}, @var{M}, @var{N}, @var{opt_linsol}, @var{opts})
## Solve the right general eigenvalue problem (lambda^2 * M + lambda * D + K) * @var{Phir} = 0
## and the left general eigenvalue problem (lambda^2 * M.' + lambda * D.' + K.') * @var{Phil} = 0
##
## @var{K} @dots{} Assembled stiffness matrix. @var{K} must not be singular
##
## @var{D} @dots{} Assembled damping matrix. @var{D} is allowed to be singular
##
## @var{M} @dots{} Assembled mass matrix. @var{M} is allowed to be singular
##
## @var{N} @dots{} Number of modes to compute
##
## @var{options} @dots{} Options passed to fem_sol_factor
##
## @var{opts} @dots{} Options passed to eigs
##
## @seealso{fem_sol_modal_damped}
## @end deftypefn

function [Phir, Phil, lambda] = fem_sol_eigsd2(K, D, M, k, opt_sol, opts_eig)
  if (nargin < 4 || nargin > 6 || nargout > 3)
    print_usage();
  endif

  if (nargin < 5)
    opt_sol = struct();
  endif

  if (nargin < 6)
    opts_eig = struct();
  endif

  if (~isfield(opts_eig, "output"))
    opts_eig.output = "reduced";
  endif

  if (~(ismatrix(K) && ismatrix(D) && ismatrix(M) && isscalar(k) && isstruct(opt_sol)))
    print_usage();
  endif

  if (~(issquare(K) && issquare(D) && issquare(M)))
    error("K, D and M must be square");
  endif

  if (~all(size(K) == size(D) & size(K) == size(M)))
    error("K, D and must have the same size");
  endif

  is_sym_K = issymmetric(K);
  is_sym_all = is_sym_K && issymmetric(D) && issymmetric(M);

  opt_sol_kf = opt_sol;
  opt_sol_kf.symmetric = is_sym_K;

  if (isfield(opt_sol_kf, "refine_max_iter"))
    opt_sol_kf.refine_max_iter = int32(0);
  endif

  n = columns(K);
  Kfact = fem_sol_factor(K, opt_sol_kf);

  ## Diagonal stiffness & saddle-point equilibration S2
  k_diag = full(abs(diag(K)));
  s2 = ones(n, 1);
  idx_pos = (k_diag > 0);

  if (any(idx_pos))
    s2(idx_pos) = 1 ./ sqrt(k_diag(idx_pos));
  endif

  if (~all(idx_pos))
    idx_zero = find(~idx_pos);
    if (any(idx_pos))
      nnz_pos = nnz(idx_pos);
      S2_pos = spdiags(s2(idx_pos), 0, nnz_pos, nnz_pos);
      K_pos_zero = abs(K(idx_pos, idx_zero));
      col_scale = full(max(S2_pos * K_pos_zero, [], 1)).';
    else
      col_scale = full(max(abs(K(:, idx_zero)), [], 1)).';
    endif
    idx_nz = (col_scale > 0);
    s2(idx_zero(idx_nz)) = 1 ./ col_scale(idx_nz);
  endif

  S2 = spdiags(s2, 0, n, n);
  M_hat = S2 * M * S2;

  ## Estimate fundamental frequency scale omega0 = ||M_hat * K_hat^{-1}||_2^{-1/2}
  mu_r = sqrt(full(sum(abs(M_hat).^2, 1))).';
  mu_max = max(mu_r);

  if (mu_max > 0)
    omega0 = 1 / sqrt(mu_max);
    f_est = M * (s2 .* sin((1:n).'));
    nrm_f = norm(s2 .* f_est);
    rho_est = 0;
    if (nrm_f > 0)
      f_est /= nrm_f;
      for it_est = 1:3
        w_est = Kfact \ f_est;
        f_new = M * w_est;
        rho_est = norm(s2 .* f_new);
        if (rho_est <= 0)
          break;
        endif
        f_est = f_new / rho_est;
      endfor
      if (rho_est > 0 && isfinite(rho_est))
        omega0 = 1 / sqrt(rho_est);
      endif
    endif
  else
    omega0 = 1;
  endif

  ## Local mass-frequency balancing: M1_r * diag(d1_r) == omega0^2 * Mred * S2
  d1_r = omega0 * sqrt(mu_r);
  inv_d1_r = zeros(n, 1);
  idx_mr = (d1_r > 0);
  inv_d1_r(idx_mr) = (omega0^2) ./ d1_r(idx_mr);

  M1_r = M * spdiags(s2 .* inv_d1_r, 0, n, n);
  D1_r_op = omega0 * D * S2;

  oper_r = @(X) fem_sol_eigsd2_modal_oper_r(M1_r, D1_r_op, Kfact, s2, d1_r, n, X);

  opts_r = opts_eig;
  opts_r.issym = false;
  opts_r.isreal = isreal(K) && isreal(D) && isreal(M);

  if (~isfield(opts_r, "p"))
    opts_r.p = min(max([4 * k, k + 2, 40]), 2 * n);
  endif

  if (~isfield(opts_r, "maxit"))
    opts_r.maxit = 2000;
  endif

  if (~isfield(opts_r, "tol") || opts_r.tol <= 0)
    opts_r.tol = eps^0.85;
  endif

  sigma = "LI";

  if (isfield(opts_r, "sigma"))
    sigma = opts_r.sigma;
    opts_r = rmfield(opts_r, "sigma");
  endif

  rndstate = rand("state");
  unwind_protect
    rand("seed", 0);
    [Vr, kappa_r, flag_r] = eigs(oper_r, 2 * n, k, sigma, opts_r);

    if (flag_r ~= 0)
      error("eigs (right) failed with status flag_r=%d", flag_r);
    endif

    if (nargout >= 3 && ~is_sym_all)
      mu_l = sqrt(full(sum(abs(M_hat).^2, 2)));
      d1_l = omega0 * sqrt(mu_l);
      inv_d1_l = zeros(n, 1);
      idx_ml = (d1_l > 0);
      inv_d1_l(idx_ml) = (omega0^2) ./ d1_l(idx_ml);

      M1_l_T = spdiags(s2 .* inv_d1_l, 0, n, n) * M;
      D1_l_op_T = omega0 * S2 * D;

      oper_l = @(X) fem_sol_eigsd2_modal_oper_l(M1_l_T, D1_l_op_T, Kfact, s2, d1_l, n, X);

      ## Keep k_l == k so eigs does not probe overdamped viscoelastic clusters
      opts_l = opts_r;
      rand("seed", 0);
      [Vl, kappa_l, flag_l] = eigs(oper_l, 2 * n, k, sigma, opts_l);

      if (flag_l ~= 0)
        error("eigs (left) failed with status flag_l=%d", flag_l);
      endif
    endif
  unwind_protect_cleanup
    rand("state", rndstate);
  end_unwind_protect

  clear Kfact;

  lambda = omega0 ./ diag(kappa_r).';
  Phir = s2 .* Vr((n + 1):(2 * n), :);

  if (nargout <= 2)
    b = zeros(columns(Phir), 1);
    for i = 1:columns(Phir)
      b(i) = -lambda(i)^2 * Phir(:, i).' * M * Phir(:, i) + Phir(:, i).' * K * Phir(:, i);
    endfor
    Phir *= diag(1 ./ sqrt(b));
  else
    if (is_sym_all)
      b = zeros(columns(Phir), 1);
      for i = 1:columns(Phir)
        b(i) = -lambda(i)^2 * Phir(:, i).' * M * Phir(:, i) + Phir(:, i).' * K * Phir(:, i);
        if (b(i) ~= 0)
          Phir(:, i) /= sqrt(b(i));
        endif
      endfor
      lambda_l = lambda;
      Phil_pool = Phir;
    else
      lambda_l = omega0 ./ diag(kappa_l).';
      Phil_pool = s2 .* Vl((n + 1):(2 * n), :);

      ## Close left pool under conjugation if an odd k split a conjugate pair
      if (opts_r.isreal)
        idx_cplx = find(imag(lambda_l) ~= 0);
        add_idx = [];
        for idx_c = 1:numel(idx_cplx)
          j = idx_cplx(idx_c);
          if (min(abs(lambda_l - conj(lambda_l(j)))) > 1e-8 * max(1, abs(lambda_l(j))))
            add_idx(end + 1) = j;
          endif
        endfor
        if (~isempty(add_idx))
          lambda_l = [lambda_l, conj(lambda_l(add_idx))];
          Phil_pool = [Phil_pool, conj(Phil_pool(:, add_idx))];
        endif
      endif

      ## Fallback shifted inverse iteration if a boundary tie missed a mode at cutoff k
      dist = abs(lambda_l(:) - lambda(:).');
      d_min = min(dist, [], 1);
      scale_lam = max(1, abs(lambda(:).'));
      idx_miss = find(d_min > 1e-4 * scale_lam);

      if (~isempty(idx_miss))
        opt_sol_c = opt_sol_kf;
        opt_sol_c.symmetric = false;
        for idx_m = 1:numel(idx_miss)
          j = idx_miss(idx_m);
          lam_j = lambda(j);
          if (min(abs(lambda_l - lam_j)) <= 1e-4 * scale_lam(j))
            continue;
          endif
          sigma_j = lam_j * (1 + 1e-7 * (1 + 1i));
          if (abs(sigma_j) == 0)
            sigma_j = 1e-7 * omega0;
          endif
          Pt = (sigma_j^2 * M + sigma_j * D + K).';
          Ptfact = fem_sol_factor(Pt, opt_sol_c);
          dPt_y = (2 * sigma_j * M + D).';
          y_j = conj(Phir(:, j));
          y_j /= norm(y_j);
          for it_inv = 1:2
            rhs_j = dPt_y * y_j;
            if (norm(rhs_j) == 0)
              rhs_j = y_j;
            endif
            y_j = Ptfact \ rhs_j;
            y_j /= norm(y_j);
          endfor
          clear Ptfact;
          lambda_l(end + 1) = lam_j;
          Phil_pool(:, end + 1) = y_j;
          if (opts_r.isreal && imag(lam_j) ~= 0)
            lambda_l(end + 1) = conj(lam_j);
            Phil_pool(:, end + 1) = conj(y_j);
          endif
        endfor
      endif
    endif

    ## Masked B-inner-product matrix G = Vl.' * B * Vr
    G = -(lambda_l(:)) .* (Phil_pool.' * M * Phir) .* (lambda(:).') ...
        + Phil_pool.' * K * Phir;

    dist = abs(lambda_l(:) - lambda(:).');
    d_min = min(dist, [], 1);
    scale_lam = max(1, abs(lambda(:).'));

    if (any(d_min > 1e-4 * scale_lam))
      error("left and right eigensolvers did not converge to matching eigenvalues");
    endif

    tol_mask = max(1e-6 * scale_lam, 100 * d_min);
    G(dist > tol_mask) = 0;

    ## Align and biorthogonalize Phil so Vl.' * B * Vr = I_k
    Phil = Phil_pool * pinv(G.');

    if (~is_sym_all)
      ## Symmetrically balance column norms while preserving Vl.' * B * Vr = I_k
      for i = 1:columns(Phir)
        s = sqrt(norm(Phir(:, i)) / norm(Phil(:, i)));
        Phir(:, i) /= s;
        Phil(:, i) *= s;
      endfor
    endif
  endif

  switch (opts_eig.output)
    case "reduced"
    case "full"
      Phir = [Phir * diag(lambda);
              Phir];
      Phil = [Phil * diag(lambda);
              Phil];
    otherwise
      warning("unknown option output=\"%s\"", opts.output);
  endswitch
endfunction


function Y = fem_sol_eigsd2_modal_oper_r(M1_r, D1_r_op, Kf, s2, d1_r, n, X)
  u1 = X(1:n, :);
  u2 = X((n + 1):(2 * n), :);
  Y = [d1_r .* u2;
       -(Kf \ (M1_r * u1 + D1_r_op * u2)) ./ s2];
endfunction

function Y = fem_sol_eigsd2_modal_oper_l(M1_l_T, D1_l_op_T, Kf, s2, d1_l, n, X)
  v1 = X(1:n, :);
  v2 = X((n + 1):(2 * n), :);
  rhs_T = v1.' * M1_l_T + v2.' * D1_l_op_T;
  Y = [d1_l .* v2;
       -((rhs_T / Kf).') ./ s2];
endfunction


%!test
%! for i=1:4
%! switch (i)
%! case 1
%! mat_ass.Mred = [1, 1;
%!                 1, 2];
%! mat_ass.Kred = [1, -1;
%!                -1, 2];
%! mat_ass.Dred = [1, -1;
%!                -1,  1];
%! case 2
%! mat_ass.Mred = [1, 1, 0;
%!                 1, 2, 1;
%!                 0, 1, 2];
%! mat_ass.Kred = [1, -1,  0;
%!                -1,  2, -1;
%!                 0, -1,  2];
%! mat_ass.Dred = [1, -1,  0;
%!                -1,  2, -1;
%!                 0, -1,  2];
%! case 3
%! mat_ass.Mred = [2.0, 0.5, 0.0;
%!                 0.1, 3.0, 0.4;
%!                 0.0, 0.2, 1.5];
%! mat_ass.Kred = [4.0, -1.5,  0.2;
%!                -0.5,  5.0, -1.2;
%!                 0.1, -0.8,  3.5];
%! mat_ass.Dred = [ 0.20, -0.30,  0.05;
%!                  0.30,  0.25, -0.20;
%!                 -0.05,  0.20,  0.15];
%! case 4
%! beta = 1e-5;
%! mat_ass.Mred = diag([2.2e-3, 1.3e2, 1.5e-8, 1.5e-8, 1.5e-8, 1.5e-8]);
%! Ks = [ 1.0e2, -2.0e2, -5.0e1,  0.0,    0.0,    0.0;
%!       -2.0e2,  5.0e6,  0.0,   -1.0e3,  0.0,    0.0;
%!       -5.0e1,  0.0,    2.6e5, -1.0e5,  0.0,    0.0;
%!        0.0,   -1.0e3, -1.0e5,  2.6e5, -1.0e5,  0.0;
%!        0.0,    0.0,    0.0,   -1.0e5,  2.6e5, -1.0e5;
%!        0.0,    0.0,    0.0,    0.0,   -1.0e5,  2.6e5];
%! Ka = zeros(6, 6);
%! Ka(1, 2) = 5.0e2;
%! Ka(2, 1) = -5.0e2;
%! Ka(3, 4) = 1.0e4;
%! Ka(4, 3) = -1.0e4;
%! mat_ass.Dred = beta * Ks;
%! mat_ass.Kred = Ks + Ka;
%! endswitch
%! mat_ass.Tred = eye(columns(mat_ass.Kred));
%! mesh.nodes = zeros(columns(mat_ass.Kred), 6);
%! opt_sol.solver = "umfpack";
%! opt_eig.output = "full";
%! dof_map.ndof = repmat(int32(-1), size(mesh.nodes));
%! dof_map.ndof(:, 1) = 1:rows(mesh.nodes);
%! dof_map.domain = FEM_DO_STRUCTURAL;
%! dof_map.totdof = columns(mat_ass.Kred);
%! dof_map.idx_node = int32(1:dof_map.totdof);
%! k = columns(mat_ass.Kred);
%! [Phir1, lambda1] = fem_sol_eigsd(mat_ass.Kred, mat_ass.Dred, mat_ass.Mred, k, opt_sol, opt_eig);
%! Phir1 = Phir1((columns(mat_ass.Kred) + 1):end, :);
%! if (issymmetric(mat_ass.Mred) && issymmetric(mat_ass.Kred))
%!   [Phir1] = fem_sol_modes_scale(mat_ass.Mred, mat_ass.Kred, lambda1, Phir1);
%! endif
%! [Phir2, Phil2, lambda2] = fem_sol_eigsd2(mat_ass.Kred, mat_ass.Dred, mat_ass.Mred, k, opt_sol, opt_eig);
%! Phir2 = Phir2((columns(mat_ass.Kred) + 1):end, :);
%! Phil2 = Phil2((columns(mat_ass.Kred) + 1):end, :);
%! A = [mat_ass.Dred, mat_ass.Kred;
%!      mat_ass.Kred, zeros(size(mat_ass.Kred))];
%! B = [-mat_ass.Mred, zeros(size(mat_ass.Mred));
%!      zeros(size(mat_ass.Mred)), mat_ass.Kred];
%! C = B \ A;
%! [Vr, kappa] = eig(A, B);
%! lambda = diag(kappa).';
%! [~, idx] = sortrows([imag(lambda)(:), real(lambda)(:)], [1, 2]);
%! lambda = lambda(idx);
%! Vr = Vr(:, idx);
%! Vl = inv(B * Vr).';
%! assert(Vl.' * A * Vr, diag(lambda), eps^0.7 * max(abs(lambda)));
%! assert(Vl.' * B * Vr, eye(size(B)), eps^0.7);
%! assert(Vr \ (C * Vr), diag(lambda), eps^0.7 * max(abs(lambda)));
%! x2 = Phir2;
%! y2 = Phil2;
%! for j=1:columns(x2)
%!   assert((lambda2(j)^2 * mat_ass.Mred + lambda2(j) * mat_ass.Dred + mat_ass.Kred) * x2(:, j), zeros(rows(x2), 1), eps^0.8 * norm(mat_ass.Kred));
%!   assert(y2(:, j).' * (lambda2(j)^2 * mat_ass.Mred + lambda2(j) * mat_ass.Dred + mat_ass.Kred), zeros(1, rows(y2)), eps^0.8 * norm(mat_ass.Kred));
%! endfor
%! I1_2 = -diag(lambda2) * y2.' * mat_ass.Mred * x2 * diag(lambda2) + y2.' * mat_ass.Kred * x2;
%! I2_2 = diag(lambda2) * y2.' * mat_ass.Dred * x2 * diag(lambda2) + diag(lambda2) * y2.' * mat_ass.Kred * x2 + y2.' * mat_ass.Kred * x2 * diag(lambda2);
%! assert(I1_2, eye(size(I1_2)), eps^0.8);
%! assert(I2_2, diag(lambda2), eps^0.8 * max(abs(lambda2)));
%! if (issymmetric(mat_ass.Mred) && issymmetric(mat_ass.Dred) && issymmetric(mat_ass.Kred))
%!   x1 = Phir1;
%!   I1_1 = -diag(lambda1) * x1.' * mat_ass.Mred * x1 * diag(lambda1) + x1.' * mat_ass.Kred * x1;
%!   I2_1 = diag(lambda1) * x1.' * mat_ass.Dred * x1 * diag(lambda1) + diag(lambda1) * x1.' * mat_ass.Kred * x1 + x1.' * mat_ass.Kred * x1 * diag(lambda1);
%!   assert(I1_1, eye(k), eps^0.8);
%!   assert(I2_1, diag(lambda1), eps^0.8 * max(abs(lambda1)));
%! endif
%! endfor
