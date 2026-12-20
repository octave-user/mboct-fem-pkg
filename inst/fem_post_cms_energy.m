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
## @deftypefn {Function File} @var{sol_dyn} = fem_post_cms_energy(@var{sol_dyn}, @var{cms_data})
##
## Evaluate the kinetic, potential and dissipated energy of flexible bodies.
## Rigid body motion of the flexible body is considered for the kinetic energy.
## Stress stiffening effects are not yet considered.
##
## @var{sol_dyn} @dots{} modal solution returned from fem_post_cms_sol_import
##
## @var{cms_data} @dots{} struct array containing mesh, dof_map, and mat_ass fields of several flexible bodies
##
## @seealso{fem_post_cms_sol_import}
## @end deftypefn

function sol_dyn = fem_post_cms_energy(sol_dyn, cms_data, block_size)
  if (nargin < 2 || nargin > 3 || nargout > 1)
    print_usage();
  endif

  if (nargin < 3)
    block_size = 100;
  endif

  block_size = min(numel(sol_dyn.t), block_size);

  if (~isfield(sol_dyn, "g"))
    error("missing field sol_dyn.g");
  endif

  for i=1:numel(sol_dyn.bodies)
    dm = cms_data(i).mat_ass.dm;
    f = cms_data(i).mesh.nodes(:, 1:3).' - cms_data(i).mesh.nodes(cms_data(i).cms_opt.nodes.modal.number, 1:3).';
    S = cms_data(i).mat_ass.S;
    Inv3 = cms_data(i).mat_ass.Inv3;
    Kred = cms_data(i).mat_ass.Kred;
    Dred = cms_data(i).mat_ass.Dred;

    sol_dyn.bodies(i).Wkin = zeros(1, numel(sol_dyn.t));
    sol_dyn.bodies(i).Wpot = zeros(1, numel(sol_dyn.t));
    sol_dyn.bodies(i).Wtau = zeros(1, numel(sol_dyn.t));
    sol_dyn.bodies(i).Wdiss = zeros(1, numel(sol_dyn.t));

    for j=1:block_size:columns(sol_dyn.bodies(i).X)
      idx_t = j:min(columns(sol_dyn.bodies(i).X), j + block_size - 1);

      g = sol_dyn.g(:, idx_t);
      q = sol_dyn.bodies(i).q(:, idx_t);
      qdot = sol_dyn.bodies(i).qdot(:, idx_t);

      U = fem_post_cms_expand_body(cms_data(i).mesh, ...
                                   cms_data(i).dof_map, ...
                                   cms_data(i).mat_ass, ...
                                   q);

      UP = fem_post_cms_expand_body(cms_data(i).mesh, ...
                                    cms_data(i).dof_map, ...
                                    cms_data(i).mat_ass, ...
                                    qdot);

      X0 = sol_dyn.bodies(i).X(:, idx_t);
      XP0 = sol_dyn.bodies(i).XP(:, idx_t);
      R0 = sol_dyn.bodies(i).R(:, :, idx_t);
      W0 = sol_dyn.bodies(i).W(:, idx_t);

      sol_tmp_j.vel = zeros(rows(cms_data(i).dof_map.ndof), columns(cms_data(i).dof_map.ndof), numel(idx_t));

      for k=1:numel(idx_t)
        sol_tmp_j.vel(:, 1:3, k) = (R0(:, :, k).' * XP0(:, k) + skew(R0(:, :, k).' * W0(:, k)) * (f + U(:, 1:3, k).') + UP(:, 1:3, k).').';
        sol_tmp_j.vel(:, 4:6, k) = (R0(:, :, k).' * W0(:, k) + UP(:, 4:6, k).').';
        sol_dyn.bodies(i).Wtau(idx_t(k)) = 0.5 * q(:, k).' * Kred * q(:, k);
        sol_dyn.bodies(i).Wpot(idx_t(k)) = -g(:, k).' * (dm * X0(:, k) + R0(:, :, k) * (S + Inv3 * q(:, k)));
        sol_dyn.bodies(i).Wdiss(idx_t(k)) = qdot(:, k).' * Dred * qdot(:, k);
      endfor

      load_case_tmp_j = struct();

      sol_dyn.bodies(i).Wkin(idx_t) = fem_ass_matrix(cms_data(i).mesh, ...
                                                     cms_data(i).dof_map, ...
                                                     [FEM_SCA_KINETIC_ENERGY_RE], ...
                                                     load_case_tmp_j, ...
                                                     sol_tmp_j);
    endfor
    sol_dyn.bodies(i).Wpot += sol_dyn.bodies(i).Wtau;
    sol_dyn.bodies(i).Wdiss = cumtrapz(sol_dyn.t, sol_dyn.bodies(i).Wdiss);
  endfor
endfunction
