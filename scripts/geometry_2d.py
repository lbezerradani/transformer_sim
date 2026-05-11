import gmsh
import math

def process_geometry_with_air(core_tags, coil_tags):
    occ = gmsh.model.occ

    air_box_width = 3200
    air_box_height = 1800

    air_box = occ.addRectangle(-1600, -900, 0, air_box_width, air_box_height)

    object_entities = [(2, air_box)]
    tool_entities = [(2, tag) for tag in core_tags + coil_tags]

    out, out_map = occ.fragment(object_entities, tool_entities)
    occ.synchronize()

    #Tests the conservation of area after the fragment action
    all_surfs = [s[1] for s in gmsh.model.get_entities(2)]
    total_air_area = air_box_width * air_box_height
    mass_conservation_geometry_test(total_air_area, all_surfs)

    new_core_tags = []
    for i in range(len(core_tags)):
        new_core_tags.append(out_map[i + 1][0][1])

    new_coil_tags = []
    offset = len(core_tags)
    for i in range(len(coil_tags)):
        new_coil_tags.append(out_map[i + 1 + offset][0][1])

    used_tags = set(new_core_tags + new_coil_tags)
    final_air_tags = [t for t in all_surfs if t not in used_tags]

    topological_attribution_test(new_core_tags, new_coil_tags, final_air_tags, all_surfs)

    return final_air_tags, new_core_tags, new_coil_tags, air_box_width

def diagnostic_list_vertical_edges(target_edges_by_x, temp_core_tags, temp_coil_tags, air_box_width, tolerance):

    gmsh.model.occ.synchronize()
    entities = [(2,tag) for tag in temp_core_tags + temp_coil_tags]
    boundary_edges = gmsh.model.get_boundary(entities, combined=True, oriented=False)

    target_core_edge_tags = []
    target_coil_edge_tags = []

    air_x_limits = [-air_box_width / 2, air_box_width / 2]

    for _, edge_tag in boundary_edges:
        min_x, min_y, _, max_x, max_y, _ = gmsh.model.get_bounding_box(1, edge_tag)

        if abs(max_x - min_x) < 1e-6:
            current_x = min_x

            is_core = False
            for target_x in target_edges_by_x:
                if abs(current_x - target_x) < tolerance:
                    target_core_edge_tags.append(edge_tag)
                    is_core = True
                    break

            if not is_core:
                is_air_boundary = any(abs(current_x - x) < tolerance for x in air_x_limits)
                if not is_air_boundary:
                    target_coil_edge_tags.append(edge_tag)

    return target_core_edge_tags,target_coil_edge_tags

def mass_conservation_geometry_test(total_area_targeted, all_surfaces):
    current_tags = all_surfaces

    current_total_area = sum([gmsh.model.occ.get_mass(2, tag) for tag in current_tags])
    if math.isclose(current_total_area, total_area_targeted, rel_tol=1e-5):
        print(f"Mass Test is complete. The total area is {total_area_targeted:.2f} [mm2]")
    else:
        total_area_difference = abs(total_area_targeted - current_total_area)
        print(f"Mass Test has failed. The total area difference is {total_area_difference:.2} [mm2]")

def topological_attribution_test(new_core_tags, new_coil_tags, new_air_tags, all_surfaces):
    assigned_surfaces = set(new_core_tags + new_coil_tags + new_air_tags)
    orphan_tags = [tag for tag in all_surfaces if tag not in assigned_surfaces]

    if not orphan_tags:
        print(f"Topological Attribution test is complete. All the {len(all_surfaces)} surfaces have been assigned to a material.")
        return True
    else:
        print(f"Topological Test has failed. There are {(len(orphan_tags))} surfaces without a material.")
        print(f"Orphan tags: {orphan_tags}")

        for tag in orphan_tags:
            gmsh.model.set_color([2, tag], 255, 0, 0)
        return False

def mesh_quality_test():
    element_type = 2
    local_coordinates, weights = gmsh.model.mesh.get_integration_points(element_type, "Gauss2")
    _, determinants, _ = gmsh.model.mesh.get_jacobians(2, local_coordinates)

    determinant_minimum = float(min(determinants))

    if 1e-6 > determinant_minimum:
        print(f"Bad quality mesh detected! Minimum Jacobian: {determinant_minimum: .2f}")
        return False
    else:
        print(f"Good mesh quality. Minimum Jacobian: {determinant_minimum:.2e}")
        return True

class Transformer2D:
    def __init__(self, geometry_filename, step_file_path, core_element_size, coil_element_size):
        self.geometry_filename = geometry_filename
        self.step_file = step_file_path
        self.core_element_size = core_element_size
        self.coil_element_size = coil_element_size

    def generate_mesh(self):
        gmsh.initialize()
        gmsh.model.add(self.geometry_filename) #adds a model and names it
        gmsh.merge(self.step_file)

        surfaces = gmsh.model.get_entities(2)

        temp_core_tags = []
        temp_coil_tags = []
        # Checks whether the imported model has surfaces
        if len(surfaces) == 0:
            print(f"ERROR: No surfaces detected in  {self.geometry_filename}.step file.")
        else:
            for surf in surfaces:
                tag = surf[1]  # takes the second element of the tuple
                name = gmsh.model.get_entity_name(2, tag)

                if "core" in name.lower():
                    temp_core_tags.append(tag)
                elif "coil" in name.lower():
                    temp_coil_tags.append(tag)
        print(f"Core Tags: {temp_core_tags}")
        print(f"Coil Tags: {temp_coil_tags}")

        air_tags, core_tags, coil_tags, air_box_width = process_geometry_with_air(temp_core_tags, temp_coil_tags)
        target_edges_by_x = [-400.37, -252.47, -73.94, 73.49, 252.47, 400.37]
        core_lim_width = target_edges_by_x[1] - target_edges_by_x[0]
        [core_edges_refinement, coil_edge_refinement] = diagnostic_list_vertical_edges(target_edges_by_x, temp_core_tags, temp_coil_tags, air_box_width, 0.5)

        gmsh.option.setNumber("Mesh.CharacteristicLengthExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthFromPoints", 0)
        gmsh.option.setNumber("Mesh.CharacteristicLengthFromCurvature", 0)
        gmsh.option.setNumber("Mesh.Algorithm", 5)     # "Delaunay" algorithm (Mesh.Algorithm = 5) will handle complex mesh size fields better

        air_element_size = 100

        gmsh.option.set_number("Mesh.CharacteristicLengthMax", air_element_size)

        gmsh.model.mesh.field.add("Distance", 1)
        gmsh.model.mesh.field.set_numbers(1, "CurvesList", core_edges_refinement)
        gmsh.model.mesh.field.set_number(1, "Sampling", 100)

        #Threshold Field for the Core
        gmsh.model.mesh.field.add("Threshold", 2)
        gmsh.model.mesh.field.set_number(2, "IField", 1)
        gmsh.model.mesh.field.set_number(2, "LcMin", self.core_element_size/3)
        gmsh.model.mesh.field.set_number(2, "LcMax", self.core_element_size)
        gmsh.model.mesh.field.set_number(2, "DistMin", core_lim_width / 6)
        gmsh.model.mesh.field.set_number(2, "DistMax", core_lim_width / 3)

        gmsh.model.mesh.field.add("Restrict", 3)
        gmsh.model.mesh.field.set_number(3, "IField", 2)
        gmsh.model.mesh.field.set_numbers(3, "SurfacesList", core_tags)

        gmsh.model.mesh.field.add("Distance", 4)
        gmsh.model.mesh.field.set_numbers(4, "CurvesList", coil_edge_refinement)
        gmsh.model.mesh.field.set_number(4, "Sampling", 100)

        gmsh.model.mesh.field.add("Threshold", 5)
        gmsh.model.mesh.field.set_number(5, "IField", 4)
        gmsh.model.mesh.field.set_number(5, "LcMin", self.coil_element_size)
        gmsh.model.mesh.field.set_number(5, "LcMax", air_element_size)
        gmsh.model.mesh.field.set_number(5, "DistMin", 5.0)
        gmsh.model.mesh.field.set_number(5, "DistMax", 50.0)

        gmsh.model.mesh.field.add("Min", 6)
        gmsh.model.mesh.field.set_numbers(6, "FieldsList", [5, 3])

        gmsh.model.mesh.field.set_as_background_mesh(6)

        # Global values
        #gmsh.option.setNumber("Mesh.CharacteristicLengthMin", self.element_size)
        #gmsh.option.setNumber("Mesh.CharacteristicLengthMax", self.element_size)

        gmsh.model.mesh.generate(2)

        mesh_quality = mesh_quality_test()

        if mesh_quality:
            gmsh.write(self.geometry_filename + ".vtk")
            gmsh.finalize()

        else:
            print("Mesh quality check failed.")

    def plot_mesh(self):
        import pyvista as pv

        mesh = pv.read(self.geometry_filename + '.vtk')

        faces_only = mesh.extract_cells(mesh.celltypes == 5)  # 5 is for triangles in VTK

        print(f"Total Number of Cells: {mesh.n_cells}")
        print(f"Faces Found (Triangular): {faces_only.n_cells}")

        plotter = pv.Plotter()
        plotter.set_background("white")

        if faces_only.n_cells > 0:
            plotter.add_mesh(faces_only, show_edges=True, color="white", edge_color='black', lighting=False,
                             label="Mesh")
        else:
            # If no faces are found, plot only the lines
            plotter.add_mesh(mesh, show_edges=True, color='red')

        plotter.view_xy()
        plotter.show()

        plotter.screenshot("transformer_high_res.png", window_size=[1080, 720])
