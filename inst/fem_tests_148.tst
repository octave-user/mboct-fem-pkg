## fem_tests.m:01
%!test
%! try
%! rndstate = rand("state");
%! unwind_protect
%! rand("seed", 0);
%! tol = 1e-8;
%! material.E = 210000e6;
%! material.nu = 0.3;
%! material.rho = 7850;
%! h = 10e-3 / 2;
%! geometry.l = 200e-3;
%! geometry.w = 8e-3;
%! geometry.h = 5e-3;
%! mesh_size.num_elem_l = ceil(geometry.l / h);
%! mesh_size.num_elem_w = ceil(geometry.w / h);
%! mesh_size.num_elem_h = ceil(geometry.h / h);
%! f = zeros(3, 1);
%! [mesh, load_case] = fem_pre_mesh_cube_create(geometry, mesh_size, material, f);
%! for i=1:100
%! e1 = 2 * rand(3, 1) - 1;
%! e2 = 2 * rand(3, 1) - 1;
%! e3 = cross(e1, e2);
%! e2 = cross(e3, e1);
%! R = [e1, e2, e3];
%! R /= diag(norm(R, "cols"));
%! assert(R.' * R, eye(3), eps^0.9);
%! assert(R * R.', eye(3), eps^0.9);
%! mesh.nodes = [mesh.nodes(:, 1:3) * R.', mesh.nodes(:, 4:6) * R.'];
%! load_case.g = [0; 0; -9.81];
%! [dof_map] = fem_ass_dof_map(mesh, load_case);
%! [mat_ass.K, ...
%!  mat_ass.R, ...
%!  mat_ass.dm, ...
%!  mat_ass.S] = fem_ass_matrix(mesh, ...
%!                              dof_map, ...
%!                              [FEM_MAT_STIFFNESS, ...
%!                               FEM_VEC_LOAD_CONSISTENT, ...
%!                               FEM_SCA_TOT_MASS, ...
%!                               FEM_VEC_INERTIA_M1], ...
%!                              load_case);
%! opt_sol.pre_scaling = true;
%! [sol_stat, U] = fem_sol_static(mesh, dof_map, mat_ass, opt_sol);
%! Ustrain = 0.5 * U.' * mat_ass.K * U;
%! Vext = -U.' * mat_ass.R;
%! Wpot_ref2 = -load_case.g.' * mat_ass.S;
%! sol_ref.def = zeros(size(mesh.nodes));
%! [Wtau_ref, Wpot_ref] = fem_ass_matrix(mesh, ...
%!                                       dof_map, ...
%!                                       [FEM_SCA_STRAIN_ENERGY_RE, ...
%!                                        FEM_SCA_POTENTIAL_ENERGY_RE], ...
%!                                       load_case, ...
%!                                       sol_ref);
%! [Wtau, Wpot] = fem_ass_matrix(mesh, ...
%!                               dof_map, ...
%!                               [FEM_SCA_STRAIN_ENERGY_RE, ...
%!                                FEM_SCA_POTENTIAL_ENERGY_RE], ...
%!                               load_case, ...
%!                               sol_stat);
%! assert(Wtau_ref, 0);
%! assert(Wtau, Ustrain, tol * Ustrain);
%! assert(Wpot_ref, Wpot_ref2, tol * Wpot_ref2);
%! assert(Wpot - Wpot_ref, 0.5 * Vext, tol * abs(Vext));
%! endfor
%! unwind_protect_cleanup
%!   rand("state", rndstate);
%! end_unwind_protect
%! catch
%!   gtest_error = lasterror();
%!   gtest_fail(gtest_error, evalin("caller", "__file"));
%!   rethrow(gtest_error);
%! end_try_catch
