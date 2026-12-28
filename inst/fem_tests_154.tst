%!test
%! rndstate = rand("state");
%! unwind_protect
%!   rand("seed", 0);
%!   tol = eps^0.9;
%!   for m=1:100
%!     N = ceil(rand() * 5 + 1);
%!     M = ceil(rand() * 5 + 1);
%!     mesh = struct();
%!     mesh.nodes = rand(N, 6);
%!     mesh.materials = struct();
%!     mesh.material_data = struct()([]);
%!     for i=1:N
%!       mesh.elements.bodies(i).m = rand();
%!       mesh.elements.bodies(i).J = rand(3, 3);
%!       mesh.elements.bodies(i).J *= mesh.elements.bodies(i).J.';
%!       mesh.elements.bodies(i).lcg = rand(3, 1);
%!       mesh.elements.bodies(i).nodes = i;
%!     endfor
%!     load_case_dof.locked_dof = false(size(mesh.nodes));
%!     dof_map = fem_ass_dof_map(mesh, load_case_dof);
%!     sol.def = rand(N, 6, M);
%!     load_case = struct();
%!     [mat_ass.dm, ...
%!      mat_ass.S, ...
%!      mat_ass.J, ...
%!      mat_ass.Inv3, ...
%!      mat_ass.Inv4, ...
%!      mat_ass.Inv5, ...
%!      mat_ass.Inv8, ...
%!      mat_ass.Inv9, ...
%!      mat_ass.Inv10, ...
%!      mat_ass.Inv11] = fem_ass_matrix(mesh, ...
%!                                      dof_map, ...
%!                                      [FEM_SCA_TOT_MASS, ...
%!                                       FEM_VEC_INERTIA_M1, ...
%!                                       FEM_MAT_INERTIA_J, ...
%!                                       FEM_MAT_INERTIA_INV3, ...
%!                                       FEM_MAT_INERTIA_INV4, ...
%!                                       FEM_MAT_INERTIA_INV5, ...
%!                                       FEM_MAT_INERTIA_INV8, ...
%!                                       FEM_MAT_INERTIA_INV9, ...
%!                                       FEM_MAT_INERTIA_INV10, ...
%!                                       FEM_MAT_INERTIA_INV11], ...
%!                                      load_case, ...
%!                                      sol);
%!     dm = 0;
%!     S = zeros(3, 1);
%!     J = zeros(3, 3);
%!     Inv3 = zeros(3, M);
%!     Inv4 = zeros(3, M);
%!     Inv5 = zeros(3, M, M);
%!     Inv8 = zeros(3, 3, M);
%!     Inv9 = zeros(3, 3, M, M);
%!     Inv10 = zeros(3, 3, M);
%!     Inv11 = zeros(3, M);
%!     for i=1:numel(mesh.elements.bodies)
%!       mi = mesh.elements.bodies(i).m;
%!       fi = mesh.nodes(mesh.elements.bodies(i).nodes, 1:3).' + mesh.elements.bodies(i).lcg;
%!       Ji = mesh.elements.bodies(i).J;
%!       nodei = mesh.elements.bodies(i).nodes;
%!       Ui = reshape(sol.def(nodei, 1:3, :), 3, M);
%!       Vi = reshape(sol.def(nodei, 4:6, :), 3, M);
%!       dm += mi;
%!       S += mi * fi;
%!       J += Ji - mi * skew(fi) * skew(fi);
%!       Inv3 += mi * Ui;
%!       Inv4 += mi * skew(fi) * Ui + Ji * Vi;
%!       for k=1:M
%!         Inv5(:, :, k) += mi * skew(Ui(:, k)) * Ui;
%!         Inv8(:, :, k) += mi * skew(fi) * skew(Ui(:, k)).';
%!         for l=1:M
%!           Inv9(:, :, k, l) += mi * skew(Ui(:, k)) * skew(Ui(:, l));
%!         endfor
%!         Inv10(:, :, k) += skew(Vi(:, k)) * Ji;
%!       endfor
%!       Inv11 += Ji * Vi;
%!     endfor
%!     assert(mat_ass.dm, dm, tol * dm);
%!     assert(mat_ass.S, S, tol * norm(S));
%!     assert(mat_ass.J, J, tol * norm(J));
%!     assert(mat_ass.Inv3, Inv3, tol * norm(Inv3));
%!     assert(mat_ass.Inv4, Inv4, tol * norm(Inv4));
%!     for k=1:M
%!       assert(mat_ass.Inv5(:, :, k), Inv5(:, :, k), tol * norm(Inv5(:, :, k)));
%!       assert(mat_ass.Inv8(:, :, k), Inv8(:, :, k), tol * norm(Inv8(:, :, k)));
%!       for l=1:M
%!         assert(mat_ass.Inv9(:, :, k, l), Inv9(:, :, k, l), tol * norm(Inv9(:, :, k, l)));
%!       endfor
%!       assert(mat_ass.Inv10(:, :, k), Inv10(:, :, k), tol * norm(Inv10(:, :, k)));
%!     endfor
%!     assert(mat_ass.Inv11, Inv11, tol * norm(Inv11));
%!   endfor
%! unwind_protect_cleanup
%!   rand("state", rndstate);
%! end_unwind_protect
