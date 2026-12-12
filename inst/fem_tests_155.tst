%!test
%! mesh.nodes = [10e-3, 0, 0, 0, 0, 0;
%!               20e-3, 0, 0, 0, 0, 0];
%! mesh.materials = struct();
%! mesh.material_data = struct()([]);
%! mesh.elements.bodies(1).m = 1.5;
%! mesh.elements.bodies(1).lcg = [20e-3; 10e-3; 7e-3];
%! mesh.elements.bodies(1).J = diag([0.01, 0.04, 0.03]);
%! mesh.elements.bodies(1).nodes = 1;
%! mesh.elements.bodies(2).m = 2.5;
%! mesh.elements.bodies(2).lcg = [15e-3; 8e-3; 2e-3];
%! mesh.elements.bodies(2).J = diag([0.05, 0.08, 0.09]);
%! mesh.elements.bodies(2).nodes = 2;
%! mesh.elements.springs(1).nodes = 1;
%! mesh.elements.springs(1).K = diag([1e6, 1e6, 1e6, 1e3, 1e3, 1e3]);
%! mesh.elements.springs(1).F = zeros(6, 1);
%! load_case_dof.locked_dof = false(size(mesh.nodes));
%! load_case_dof.locked_dof(2, :) = true;
%! cms_opt.nodes.modal.number = 2;
%! cms_opt.nodes.modal.name = "node_id_modal";
%! cms_opt.nodes.interfaces(1).number = 1;
%! cms_opt.nodes.interfaces(1).name = "node_id_interface1";
%! cms_opt.element_name = "elem_id_modal";
%! cms_opt.solver = "umfpack"; ## FIXME: Pardiso cannot factor the matrix
%! [cms_data.mesh, ...
%!  cms_data.mat_ass, ...
%!  cms_data.dof_map, ...
%!  cms_data.sol_eig, ...
%!  cms_data.cms_opt] = fem_cms_create(mesh, ...
%!                                     load_case_dof, ...
%!                                     cms_opt);
%! filename = [];
%! unwind_protect
%!   filename = tempname();
%!   fem_cms_export(filename, cms_data.mesh, cms_data.dof_map, cms_data.mat_ass, cms_data.cms_opt);
%! unwind_protect_cleanup
%!   if (~isempty(filename))
%!     files = dir([filename, "*"]);
%!     for i=1:numel(files)
%!       [status, msg] = unlink(fullfile(files(i).folder, files(i).name));
%!     endfor
%!   endif
%! end_unwind_protect
