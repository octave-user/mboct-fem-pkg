%!test
%! try
%! pkg load mbdyn_util_oct;
%! f_plot = false;
%! if (f_plot)
%!   close all;
%! endif
%! m1 = 1.5e-3;
%! J1 = [0.01e3,    0,    0;
%!          0, 0.02e3,    0;
%!          0,    0, 0.05e3];
%! lcg1 = [10; 20; 30];
%! L = 1000;
%! tol = 1e-9;
%! dt = 1e-3;
%! T = 1;
%! w = 10;
%! h = 50;
%! c2 = 0.291;
%! E = 210000;
%! nu = 0.3;
%! G = E / (2 * (1 + nu));
%! rho = 7850e-12;
%! A = w * h;
%! Ay = 5 / 6 * w * h;
%! Az = 5 / 6 * w * h;
%! It = c2 * h * w^3;;
%! Iy = w * h^3 / 12;
%! Iz = w^3 * h / 12;
%! R = euler123_to_rotation_matrix([20; 30; 15] * pi / 180);
%! X1 = zeros(3, 1);
%! X2 = [L; 0; 0];
%! N = 100;
%! mesh.nodes = zeros(N, 6);
%! for j=1:N
%!   mesh.nodes(j, 1:3) = (R * ((X2 - X1) * (j - 1) / (N - 1) + X1)).';
%! endfor
%! mesh.material_data.E = E;
%! mesh.material_data.nu = nu;
%! mesh.material_data.rho = rho;
%! D = [5e-2, 1e-2];
%! f = [30, 500];
%! [mesh.material_data.alpha, mesh.material_data.beta] = fem_pre_mat_rayleigh_damping(D, f);
%! mesh.materials.beam2 = ones(N - 1, 1, "int32");
%! for j=1:N - 1
%!   mesh.elements.beam2(j).nodes = int32([j, j + 1]);
%!   mesh.elements.beam2(j).section.A = A;
%!   mesh.elements.beam2(j).section.Ay = Ay;
%!   mesh.elements.beam2(j).section.Az = Az;
%!   mesh.elements.beam2(j).section.It = It;
%!   mesh.elements.beam2(j).section.Iy = Iy;
%!   mesh.elements.beam2(j).section.Iz = Iz;
%!   mesh.elements.beam2(j).e2 = R * [0; -1; 0];
%! endfor
%! mesh.elements.bodies(1).m = m1;
%! mesh.elements.bodies(1).J = J1;
%! mesh.elements.bodies(1).lcg = lcg1;
%! mesh.elements.bodies(1).nodes = rows(mesh.nodes);
%! mesh.elements.springs(1).nodes = N;
%! mesh.elements.springs(1).K = diag([1e3, 1e3, 1e3, 1e1, 1e1, 1e1]);
%! mesh.elements.springs(1).F = zeros(6, 1);
%! mesh.elements.dashpots(1).nodes = rows(mesh.nodes);
%! mesh.elements.dashpots(1).D = diag([1e1, 1e1, 1e1, 1e0, 1e0, 1e0]);
%! load_case_dof.locked_dof = false(size(mesh.nodes));
%! load_case_dof.locked_dof(1, :) = true;
%! load_case.g = [0; 0; -9.81e3];
%! [dof_map] = fem_ass_dof_map(mesh, load_case_dof);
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
%! t = 0:dt:T;
%! opt_tran.solver = "umfpack";
%! opt_tran.pre_scaling = true;
%! opt_tran.refine_max_iter = int32(50);
%! U = Udot = Uddot = zeros(dof_map.totdof, numel(t));
%! [tran_data, ...
%!  Uddot(:, 1), ...
%!  res_err] = fem_sol_transient_init2(dof_map, ...
%!                                     mat_ass, ...
%!                                     dt, ...
%!                                     opt_tran, ...
%!                                     U(:, 1), ...
%!                                     Udot(:, 1), ...
%!                                     mat_ass.R);
%! fprintf(stderr, "Step(1): %g\n", res_err);
%! for i=2:numel(t)
%!   [U(:, i), ...
%!    Udot(:, i), ...
%!    Uddot(:, i), ...
%!    res_err] = fem_sol_transient_step(U(:, i - 1), ...
%!                                      Udot(:, i - 1), ...
%!                                      Uddot(:, i - 1), ...
%!                                      mat_ass.R, ...
%!                                      tran_data);
%!   fprintf(stderr, "Step(%d): %g\n", i, res_err);
%! endfor
%! sol_tran.t = t;
%! sol_tran.def = fem_post_def_nodal(mesh, dof_map, U);
%! sol_tran.vel = fem_post_def_nodal(mesh, dof_map, Udot);
%! [Wkin, Wpot] = fem_ass_matrix(mesh, ...
%!                               dof_map, ...
%!                               [FEM_SCA_KINETIC_ENERGY_RE, ...
%!                                FEM_SCA_POTENTIAL_ENERGY_RE], ...
%!                               repmat(load_case, 1, numel(t)), ...
%!                               sol_tran);
%! Pdiss = zeros(1, numel(t) - 1);
%! for i=2:numel(t)
%!   Udot_i = 0.5 * (Udot(:, i) + Udot(:, i - 1));
%!   Pdiss(i - 1) = Udot_i.' * mat_ass.D * Udot_i;
%! endfor
%! Wdiss = [0, cumsum(Pdiss * dt)];
%! Wtot = Wkin + Wpot + Wdiss;
%! if (f_plot)
%! figure("visible", "off");
%! hold on;
%! plot(t, Wkin, "-;Wkin;r");
%! plot(t, Wpot, "-;Wpot;b");
%! plot(t, Wdiss, "-;Wdiss;g");
%! plot(t, Wtot, "-;Wtot;k");
%! xlabel("t [s]");
%! ylabel("W [Nmm]");
%! title("energy balance");
%! grid minor on;
%! endif
%! assert(max(abs(Wtot - Wtot(1))) < tol * max(Wkin));
%! catch
%!   gtest_error = lasterror();
%!   gtest_fail(gtest_error, evalin("caller", "__file"));
%!   rethrow(gtest_error);
%! end_try_catch
