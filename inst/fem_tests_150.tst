## fem_tests.m:35
%!test
%! try
%! pkg load mbdyn_util_oct;
%! ## TEST 35
%! state = rand("state");
%! unwind_protect
%! rand("seed", 0);
%! for i=1:30
%! m1 = rand() / 1000;
%! J1 = [0.01, 0, 0;
%!          0, 0.02, 0;
%!          0,    0, 0.05];
%! lcg1 = rand(3, 1) * 100;
%! L = 1000;
%! tol = 1e-8;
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
%! R = euler123_to_rotation_matrix(2 * pi * rand(3, 1));
%! X1 = zeros(3, 1);
%! X2 = [L; 0; 0];
%! N = 10;
%! mesh.nodes = zeros(N, 6);
%! for j=1:N
%!   mesh.nodes(j, 1:3) = (R * ((X2 - X1) * (j - 1) / (N - 1) + X1)).';
%! endfor
%! mesh.material_data.E = E;
%! mesh.material_data.nu = nu;
%! mesh.material_data.rho = rho;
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
%! mesh.elements.springs(1).K = diag([1e6, 1e6, 1e6, 1e5, 1e5, 1e5]);
%! mesh.elements.springs(1).F = zeros(6, 1);
%! load_case_dof.locked_dof = false(size(mesh.nodes));
%! load_case_dof.locked_dof(1, :) = true;
%! load_case(1).g = [0; 0; -9.81];
%! load_case(2).g = [9.81; 0; 0];
%! [dof_map] = fem_ass_dof_map(mesh, load_case_dof);
%! [mat_ass.K, ...
%!  mat_ass.R] = fem_ass_matrix(mesh, ...
%!                              dof_map, ...
%!                              [FEM_MAT_STIFFNESS, ...
%!                               FEM_VEC_LOAD_CONSISTENT], ...
%!                              load_case);
%! [sol_stat, U] = fem_sol_static(mesh, dof_map, mat_ass);
%! Ustrain = Vext = zeros(1, columns(mat_ass.R));
%! for j=1:columns(mat_ass.R)
%!   Ustrain(j) = 0.5 * U(:, j).' * mat_ass.K * U(:, j);
%!   Vext(j) = -U(:, j).' * mat_ass.R(:, j);
%! endfor
%! [Wtau, Wpot] = fem_ass_matrix(mesh, ...
%!                               dof_map, ...
%!                               [FEM_SCA_STRAIN_ENERGY_RE, ...
%!                                FEM_SCA_POTENTIAL_ENERGY_RE], ...
%!                               load_case, ...
%!                               sol_stat);
%! assert(Wtau, Ustrain, tol * Ustrain);
%! assert(Wpot, 0.5 * Vext, tol * abs(Vext));
%! endfor
%! unwind_protect_cleanup
%! rand("state", state);
%! end_unwind_protect
%! catch
%!   gtest_error = lasterror();
%!   gtest_fail(gtest_error, evalin("caller", "__file"));
%!   rethrow(gtest_error);
%! end_try_catch
