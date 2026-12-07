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

function sol_dyn = fem_post_cms_energy(sol_dyn, cms_data)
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
    sol_dyn.bodies(i).Wdiss = zeros(1, numel(sol_dyn.t) - 1);

    for j=1:columns(sol_dyn.bodies(i).X)
      U = fem_post_cms_expand_body(cms_data(i).mesh, ...
                                   cms_data(i).dof_map, ...
                                   cms_data(i).mat_ass, ...
                                   sol_dyn.bodies(i).q(:, j));
      UP = fem_post_cms_expand_body(cms_data(i).mesh, ...
                                    cms_data(i).dof_map, ...
                                    cms_data(i).mat_ass, ...
                                    sol_dyn.bodies(i).qdot(:, j));
      X0 = sol_dyn.bodies(i).X(:, j);
      XP0 = sol_dyn.bodies(i).XP(:, j);
      R0 = sol_dyn.bodies(i).R(:, :, j);
      W0 = sol_dyn.bodies(i).W(:, j);
      XP = R0.' * XP0 + skew(R0.' * W0) * (f + U(:, 1:3).') + UP(:, 1:3).';

      g = sol_dyn.g(:, j);
      q = sol_dyn.bodies(i).q(:, j);
      qdot = sol_dyn.bodies(i).qdot(:, j);

      sol_tmp_j.vel = zeros(size(cms_data(i).dof_map.ndof));
      sol_tmp_j.vel(:, 1:3) = XP.';

      load_case_tmp_j = struct();

      sol_dyn.bodies(i).Wkin(j) = fem_ass_matrix(cms_data(i).mesh, ...
                                                 cms_data(i).dof_map, ...
                                                 [FEM_SCA_KINETIC_ENERGY_RE], ...
                                                 load_case_tmp_j, ...
                                                 sol_tmp_j);
      sol_dyn.bodies(i).Wtau(j) = 0.5 * q.' * Kred * q;
      sol_dyn.bodies(i).Wpot(j) = -g.' * (dm * X0 + R0 * (S + Inv3 * q));
    endfor

    for j=1:columns(sol_dyn.bodies(i).X) - 1
      qdot = mean(sol_dyn.bodies(i).qdot(:, j:j + 1), 2);
      sol_dyn.bodies(i).Wdiss(j) = qdot.' * Dred * qdot;
    endfor

    sol_dyn.bodies(i).Wpot += sol_dyn.bodies(i).Wtau;
    sol_dyn.bodies(i).Wdiss = [0, cumsum((sol_dyn.t(2:end) - sol_dyn.t(1:end - 1)).' .* sol_dyn.bodies(i).Wdiss)];
  endfor
endfunction
