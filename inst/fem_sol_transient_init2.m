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
## @deftypefn {Function File} [@var{data}] = fem_sol_transient_init2(@var{dof_map}, @var{mat_ass}, @var{dt}, @var{options})
## @deftypefnx {} [@var{data}, @var{dU_dt2_0}, @var{res}] = fem_sol_transient_init2(@var{dof_map}, @var{mat_ass}, @var{dt}, @var{options}, @var{U_0}, @var{dU_dt_0}, @var{R_0})
## Initialize the transient solver
##
## @var{dof_map} @dots{} Degree of freedom mapping returned from fem_ass_dof_map
##
## @var{mat_ass} @dots{} Finite Element matrices returned from fem_ass_matrix
##
## @var{dt} @dots{} Time step
##
## @var{options}.delta @dots{} Coefficient for Newmark method
##
## @var{options}.alpha @dots{} Coefficient for Newmark method
##
## @var{options}.solver @dots{} String name of the linear solver
##
## @var{options}.number_of_threads @dots{} Number of threads for the linear solver
##
## @var{U_0} @dots{} Initial displacement vector
##
## @var{dU_dt_0} @dots{} Initial velocity vector
##
## @var{R_0} @dots{} Initial load vector
##
## @var{data} @dots{} Data to be passed to fem_sol_transient_step
##
## @var{dU_dt2_0} @dots{} Initial acceleration vector
##
## @end deftypefn

function [data, dU_dt2_0, res] = fem_sol_transient_init2(dof_map, mat_ass, dt, options, U_0, dU_dt_0, R_0)
  if (nargin < 4 || nargin > 7 || nargout > 3 || ((nargout >= 2) && (nargin < 7)))
    print_usage();
  endif

  data = fem_sol_transient_init(mat_ass.M, mat_ass.D, mat_ass.K, dt, options);

  if (nargout >= 2)
    [Tred, Mred] = fem_cms_constr_elim(dof_map, mat_ass);

    Mred_fact = fem_sol_factor(Mred, options);

    R_0 -= mat_ass.D * dU_dt_0 + mat_ass.K * U_0;

    dU_dt2_0 = zeros(dof_map.totdof, 1);

    dU_dt2_0(dof_map.idx_node) = Tred * (Mred_fact \ (Tred.' * R_0(dof_map.idx_node)));
  endif

  if (nargout >= 3)
    M_dU_dt2_0 = mat_ass.M * dU_dt2_0;

    res = norm(M_dU_dt2_0 - R_0) / norm(M_dU_dt2_0 + R_0);
  endif
endfunction
