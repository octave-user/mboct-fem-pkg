## fem_tests.m:01
%!test
%! try
%! ## TEST 1
%! close all;
%! material.E = 210000e6;
%! material.nu = 0.3;
%! material.rho = 7850;
%! D = [5e-2, 3e-2];
%! f = [10, 500];
%! [material.alpha, material.beta] = fem_pre_mat_rayleigh_damping(D, f);
%! dt = 0.001;
%! t = 0:dt:0.1;
%! tol = 1e-9;
%! h = 10e-3 / 2;
%! geometry.l = 1000e-3;
%! geometry.w = 10e-3;
%! geometry.h = 50e-3;
%! A = geometry.w * geometry.h;
%! Wz = geometry.h * geometry.w^2 / 6;
%! Iz = geometry.h * geometry.w^3 / 12;
%! mesh_size.num_elem_l = ceil(geometry.l / h);
%! mesh_size.num_elem_w = ceil(geometry.w / h);
%! mesh_size.num_elem_h = ceil(geometry.h / h);
%! f = [ 0; 0; 1000 ];
%! [mesh, load_case] = fem_pre_mesh_cube_create(geometry, mesh_size, material, f);
%! node_idx_master = rows(mesh.nodes) + 1;
%! node_idx_slave = find(mesh.nodes(:, 1) == geometry.l).';
%! mesh.nodes(node_idx_master, 1:3) = [geometry.l + geometry.h, 0, 0];
%! load_case.locked_dof(node_idx_master, :) = false;
%! mesh.elements.rbe3.nodes = [node_idx_master, node_idx_slave];
%! mesh.elements.rbe3.weight = ones(1, numel(node_idx_slave));
%! [dof_map] = fem_ass_dof_map(mesh, load_case);
%! [mat_ass.M, ...
%!  mat_ass.D, ...
%!  mat_ass.K, ...
%!  mat_ass.R] = fem_ass_matrix(mesh, ...
%!                              dof_map, ...
%!                              [FEM_MAT_MASS, ...
%!                               FEM_MAT_DAMPING, ...
%!                               FEM_MAT_STIFFNESS, ...
%!                               FEM_VEC_LOAD_CONSISTENT], ...
%!                              load_case);
%!
%! [sol_stat] = fem_sol_static(mesh, dof_map, mat_ass);
%! opt_tran.solver = "umfpack";
%! opt_tran.pre_scaling = true;
%! opt_tran.refine_max_iter = 50;
%! U = Udot = Uddot = zeros(dof_map.totdof, numel(t));
%! R = zeros(dof_map.totdof, 1);
%! for i=1:columns(dof_map.ndof)
%!   idx_act_dof = dof_map.ndof(:, i) > 0;
%!   U(dof_map.ndof(idx_act_dof, i), 1) = sol_stat.def(idx_act_dof, i);
%! endfor
%! [tran_sol, Uddot(:, 1), res_err] = fem_sol_transient_init2(dof_map, mat_ass, dt, opt_tran, U(:, 1), Udot(:, 1), R);
%! fprintf(stderr, "Step(0): %g\n", res_err);
%! for i=2:numel(t)
%!   [U(:, i), Udot(:, i), Uddot(:, i), res_err] = fem_sol_transient_step(U(:, i - 1), Udot(:, i - 1), Uddot(:, i - 1), R, tran_sol);
%!   fprintf(stderr, "Step(%d): %g\n", i, res_err);
%! endfor
%! sol_tran.t = t;
%! sol_tran.def = fem_post_def_nodal(mesh, dof_map, U);
%! Wkin2 = Wpot2 = Wkin = Wpot = zeros(1, numel(t));
%! for i=1:numel(t)
%!   Wkin(i) = 0.5 * Udot(:, i).' * mat_ass.M * Udot(:, i);
%!   Wpot(i) = 0.5 * U(:, i).' * mat_ass.K * U(:, i);
%!   sol_dyn.vel = sol_dyn.def = zeros(rows(mesh.nodes), 6);
%!   for j=1:6
%!     idx_act_dof = dof_map.ndof(:, j) > 0;
%!     sol_dyn.vel(idx_act_dof, j) = Udot(dof_map.ndof(idx_act_dof, j), i);
%!     sol_dyn.def(idx_act_dof, j) = U(dof_map.ndof(idx_act_dof, j), i);
%!   endfor
%!   [Wkin2(i), Wpot2(i)] = fem_ass_matrix(mesh, ...
%!                                         dof_map, ...
%!                                         [FEM_SCA_KINETIC_ENERGY_RE, ...
%!                                          FEM_SCA_STRAIN_ENERGY_RE], ...
%!                                         load_case, ...
%!                                         sol_dyn);
%! endfor
%! t2 = 0.5 * (t(2:end) + t(1:end - 1));
%! Pdiss = zeros(1, numel(t2));
%! for i=2:numel(t)
%!   Udot_i = 0.5 * (Udot(:, i) + Udot(:, i - 1));
%!   Pdiss(i - 1) = Udot_i.' * mat_ass.D * Udot_i;
%! endfor
%! Wdiss = [0, cumsum((t(2:end) - t(1:end - 1)) .* Pdiss)];
%! Wtot = Wkin + Wpot + Wdiss;
%! figure("visible", "off");
%! hold on;
%! plot(t, Wkin, "-;Wkin;r");
%! plot(t, Wpot, "-;Wpot;b");
%! plot(t, Wdiss, "-;Wdiss;g");
%! plot(t, Wkin + Wpot, "-;Wkin + Wpot;m");
%! plot(t, Wtot, "-;Wtot;k");
%! xlabel("t [s]");
%! ylabel("W [J]");
%! grid minor on;
%! title("energy balance");
%! assert_simple(max(abs(Wtot - Wtot(1))) < tol * Wtot(1));
%! assert_simple(Wkin2, Wkin, eps^0.9 * max(Wkin));
%! assert_simple(Wpot2, Wpot, eps^0.5 * max(Wpot));
%! catch
%!   gtest_error = lasterror();
%!   gtest_fail(gtest_error, evalin("caller", "__file"));
%!   rethrow(gtest_error);
%! end_try_catch
