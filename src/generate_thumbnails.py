import coot_headless_api
import json
import math
import argparse
import pandas as pd
import yaml
import math
import numpy as np
import os
from wand.image import Image
from wand.drawing import Drawing
from wand.color import Color
import shutil
import gemmi
import sys

class Thumbnails():
    def __init__(self, pandda_path, dtag):
        self.pandda_path = pandda_path
        self.dtag = dtag
        self.dataset_path = os.path.join(pandda_path, "processed_datasets", dtag)
        self.thumbnail_path = os.path.join(self.dataset_path, "thumbnails")
        self.amino_acids = [
            "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", 
            "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", 
            "THR", "TRP", "TYR", "VAL", "SEC", "PYL", "ASX", "GLX", "UNK"
        ]
    
    def _get_events_data(self):
        with open(os.path.join(self.dataset_path, "events.yaml")) as f:
            self.events_yaml = yaml.safe_load(f)
        self.events_list = [key for key in self.events_yaml.keys()]
    
    def _get_event_files(self):
        d = {}
        for event in self.events_list:
            d[event] = [f.path for f in os.scandir(self.dataset_path) 
                    if f"event_{event}" in f.name]
        self.events_files = d
    
    def get_pandda_files(self):
        self.mtz = os.path.join(self.dataset_path, f"{self.dtag}-pandda-input.mtz")
        self.pdb = os.path.join(self.dataset_path, f"{self.dtag}-pandda-input.pdb")
        try:
            self.ligand_dict = [f.path for f in os.scandir(os.path.join(self.dataset_path, "compound")) 
            if ".cif" in f.name][0]
        except FileNotFoundError:
            self.ligand_dict = [f.path for f in os.scandir(os.path.join(self.dataset_path, "ligand_files")) 
            if ".cif" in f.name][0]
        self._get_events_data()
        self._get_event_files()

    def _get_ligand_cid(self, ligand_path):
        gemmi_ligand = gemmi.read_structure(ligand_path)
        model = gemmi_ligand[0]
        chain = model[0]
        residue = chain[0]
        return(f"//{chain.name}/{residue.seqid.num}")

    
    def get_cid_for_clashing_amino_acids(self, chapi, molecule, ligand_cid, distance, clash_test = False):
        clash_status = False
        nearby_list = chapi.get_residues_near_residue(molecule, ligand_cid, distance)
        l1 = []
        for residue in nearby_list:
            l1.append(f"//{residue.chain_id}/{residue.res_no}")
            residue_name = chapi.get_residue_name(molecule, residue.chain_id, residue.res_no, residue.ins_code)
            if residue_name in self.amino_acids:
                clash_status = True
        if clash_test:
            return clash_status
        else:
            return "||".join(l1)

    def generate_scale_bar(self, step_value, fofc=False):
        with Image(width= 80, height= 500, background= "white") as image:
        
            max_val = 3
            value = step_value
            proportion = value/max_val
            top = 30
            bottom = 490
            dist = bottom - top
            new_top = bottom - (proportion * dist)
            print(f"proportion: {proportion}")
            print(f"new_top: {new_top}")

            left = 10
            right = 20

            ticks = [0, 1, 2, 3]
            tick_length = 8
            spacer = 5

            with Drawing() as draw:
                draw.fill_color = Color("transparent")
                draw.stroke_color = Color("black")
                draw.rectangle(left, top, right, bottom)

                draw.fill_color = Color("black")
                draw.stroke_color = Color("transparent")
                draw.rectangle(left, new_top, right, bottom)

                for tick in ticks:
                    tick_top = bottom - ((tick/max_val) * dist)
                    draw.line((right, tick_top), (right + tick_length, tick_top))
                    draw.font_size = 20
                    if fofc:
                        draw.text((right + tick_length + spacer), int(tick_top), f"\u00B1 {tick} \u03C3")
                    else:
                        draw.text((right + tick_length + spacer), int(tick_top), f"{tick} \u03C3")

                draw(image)
            if fofc:
                image.save(filename=f"{self.thumbnail_path}/scale_bar/fofc_bar.png")
            else:
                image.save(filename=f"{self.thumbnail_path}/scale_bar/scale_{step_value}.png")

    def generate_thumbnails(self, event_id):
        data_info = {
            "dtag": self.dtag,
            "event_idx": event_id,
            "clash_status": False,
            "flev_thumbnail": None,
            "eventmap_gif": None,
            "eventmap_thumbnail": None,
            "eventmap_contour_gif": None,
            "fofc_thumbnail": None,
            "fofc_gif": None,
            "overlay_eventmap_fofc_gif": None,
            "overlay_eventmap_fofc_thumbnail": None,
            "mtz_gif": None,
            "mtz_thumbnail": None,
            "mtz_contour_gif": None,
            "clash_gif": None,
            "clash_thumbnail": None,
            "clash_contour_gif": None
        }

        chapi = coot_headless_api.molecules_container_t(False)
        # chapi.set_max_number_of_threads(4)
        chapi.ray_trace_init()

        os.makedirs(self.thumbnail_path, exist_ok=True)
        os.makedirs(f"{self.thumbnail_path}/event_{event_id}", exist_ok=True)

        try:
            ligand_path = [value for value in self.events_files[event_id] if "autobuild" in value][0]
        except IndexError:
            autobuild_filename = self.events_yaml[event_id]["Build"]["Build Path"].split("/").pop()
            ligand_path = f"{self.dataset_path}/autobuild/{autobuild_filename}"



        imol_enc = chapi.get_imol_enc_any()
        ligand = chapi.read_coordinates(ligand_path)
        chapi.import_cif_dictionary(self.ligand_dict, imol_enc)
        mol = chapi.read_coordinates(self.pdb)


        try:
            event_map = [value for value in self.events_files[event_id] if "BDC" in value and ".mtz" in value][0]
            print(event_map)
            imol_event_map = chapi.read_mtz(event_map, "FWT", "PHWT", "", False, False)
        except IndexError:
            event_map = [value for value in self.events_files[event_id] if "BDC" in value and ".ccp4" in value][0]
            print(event_map)
            imol_event_map = chapi.read_ccp4_map(event_map, is_a_difference_map=False)

        print(self.mtz)
        try: #Need to add better testing for headers
            print("entering try for imol_mtz")
            imol_mtz = chapi.read_mtz(self.mtz, "2FOFCWT", "PH2FOFCWT", "", False, False)
        except SystemError:
            print("entering exception for imol_mtz")
            imol_mtz = chapi.read_mtz(self.mtz, "FWT", "PHWT", "", False, False)
        
        try: #Need to add better testing for headers
            print("entering try for imol_fofc")
            imol_fofc = chapi.read_mtz(self.mtz, "FOFCWT", "PHFOFCWT", "", False, False)
            imol_fofc_copy = chapi.read_mtz(self.mtz, "FOFCWT", "PHFOFCWT", "", False, False)
        except SystemError:
            print("entering except for imol_fofc")
            imol_fofc = chapi.read_mtz(self.mtz, "DELFWT", "PHDELWT", "", False, False)
            imol_fofc_copy = chapi.read_mtz(self.mtz, "DELFWT", "PHDELWT", "", False, False)            
        
        ligand_str = str(ligand)
        imol_event_map_str = str(imol_event_map)
        imol_mtz_str = str(imol_mtz)
        imol_fofc_str = str(imol_fofc)
        imol_fofc_copy_str = str(imol_fofc_copy)


        combined_mol = chapi.merge_molecules(mol, ligand_str)

        print({"ligand_str" : str(ligand),
        "imol_event_map_str" : str(imol_event_map),
        "imol_mtz_str" : str(imol_mtz),
        "imol_fofc_str" : str(imol_fofc),
        "imol_fofc_copy_str" : str(imol_fofc_copy), 
        "mol": str(mol),
        "combined_mol": str(combined_mol)})
        for item in combined_mol:
            print(item)

        ligand_cid = self._get_ligand_cid(ligand_path)

        # Identify clashes
        new_ligand_cid = f"//{combined_mol[1][0].spec.chain_id}/{combined_mol[1][0].spec.res_no}"
        data_info["clash_status"] = self.get_cid_for_clashing_amino_acids(chapi, mol, new_ligand_cid, 2, clash_test= True)
        nearby_residue_cids = self.get_cid_for_clashing_amino_acids(chapi, mol, new_ligand_cid, 3)
        clash_mol = chapi.copy_fragment_using_cid(mol, f"{new_ligand_cid}||{nearby_residue_cids}")
        clash_mol_str = str(clash_mol)
        clash_centre = chapi.get_molecule_centre(clash_mol)
        clash_coords = [clash_centre.x(), clash_centre.y(), clash_centre.z()]
        clash_diameter = chapi.get_molecule_diameter(clash_mol)
        print(f"clash_diameter: {clash_diameter}")
        clash_evv_js = chapi.get_eigenvectors_and_eigenvalues(clash_mol, "/")
        print(f"clash_evv_js: {clash_evv_js}")
        # clash_evv = json.loads(clash_evv_js)
        # clash_largest_ev = max(clash_evv['eigenvalues'])
        # clash_map_radius = 11 * math.sqrt(clash_largest_ev) / 27.0



        overlapping_residues = chapi.get_residues_near_residue(mol, new_ligand_cid, 1)
        for residue in overlapping_residues:
            residue_name = chapi.get_residue_name(mol, residue.chain_id, residue.res_no, residue.ins_code)
            if residue_name not in self.amino_acids:
                chapi.delete_residue_using_cid(mol, f"//{residue.chain_id}/{residue.res_no}")

        svg_string = chapi.get_svg_for_2d_ligand_environment_view(mol, new_ligand_cid, add_key = True)
        flev_filename = "flev.svg"
        with open(f"{self.thumbnail_path}/event_{event_id}/{flev_filename}", "w") as f:
            f.write(svg_string)
        data_info["flev_thumbnail"] = flev_filename

        evv_js = chapi.get_eigenvectors_and_eigenvalues(ligand, ligand_cid)
        evv = json.loads(evv_js)


        # Getting map contours
        rmsd_map  = chapi.get_map_rmsd_approx(imol_event_map)
        contour_level = 2 * rmsd_map / (1 - self.events_yaml[event_id]["Build"]["BDC"]) 
        mtz_contour = 1 * chapi.get_map_rmsd_approx(imol_mtz)
        fofc_contour = 3 * chapi.get_map_rmsd_approx(imol_fofc)


        N = 80
        imol_lig = chapi.copy_fragment_using_cid(ligand, ligand_cid)
        # imol_lig = chapi.copy_fragment_using_cid(imol, ligand_cid)
        # imol_masked = chapi.mask_map_by_atom_selection(imol_lig, imol_map, "//", atom_mask_radius, True)
        lig_centre = chapi.get_molecule_centre(imol_lig)
        largest_ev = max(evv['eigenvalues'])
        map_radius = 11 * math.sqrt(largest_ev) / 27.0
        map_diameter = chapi.get_molecule_diameter(ligand)
        print(f"map_diameter: {map_diameter}")
        # map_diameter = 2 * map_radius
        amp_deg = 50.0
        dist = 15
        ortho_h = map_diameter * 1.2
        C = [lig_centre.x(), lig_centre.y(), lig_centre.z()]
        L = [0.5, -1.0, 0.8] #Light coded within coot


        # Orient the rock from the ligand eigenvectors (ascending eigenvalue):
        #   e0 = thinnest -> view direction, e1 = middle -> up (vertical),
        #   e2 = widest   -> horizontal (long axis of the ligand lies horizontal).
        ev = evv['eigenvectors']
        e0 = ev[0]
        print(f"E2:{ev[2]}")
        if np.dot(e0, L) < 0: 
            e0 = [-c for c in ev[0]]   # negate: view from the front (not through the back)
        e1 = ev[1]
        def cross(a, b):
            return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]
        e1xe0 = cross(e1, e0)   # constant; rock is a rotation of e0 about the up axis e1


        # Rendering information
        render_info = {
            "image_width": 500,
            "image_height": 500,
            "n_accumulation_frames": 4,
            "centre": C
            }


        event_render_info = {
                ligand_str : {"colour_mode": "COLOUR-BY-CHAIN-AND-DICTIONARY",
                    "bonds_width": 0.10, "atom_radius_to_bond_width_ratio": 1.2},
                imol_event_map_str: {"style": "lines", "map_radius": map_radius,
                    "map_line_width": 0.01, "map_colour": [1, 0.65, 0],
                    "map_contour_level": contour_level}
            }

        event_fofc_render_info = {
                ligand_str : {"colour_mode": "COLOUR-BY-CHAIN-AND-DICTIONARY",
                    "bonds_width": 0.10, "atom_radius_to_bond_width_ratio": 1.2},
                imol_event_map_str: {"style": "lines", "map_radius": map_radius,
                    "map_line_width": 0.01, "map_colour": [1, 0.65, 0],
                    "map_contour_level": contour_level},
                imol_mtz_str: {"style": "lines", "map_radius": map_radius,
                    "map_contour_level": mtz_contour,
                    "map_line_width": 0.01, "map_colour": [0, 0, 1]},
                imol_fofc_str: {"style": "lines", "map_radius": map_radius,
                    "map_contour_level": -fofc_contour,
                    "map_line_width": 0.01, "map_colour": [0.9, 0.2, 0.2]},
                imol_fofc_copy_str: {"style": "lines", "map_radius": map_radius,
                    "map_contour_level": fofc_contour,
                    "map_line_width": 0.01, "map_colour": [0.2, 0.9, 0.2]}
            }

        fofc_render_info = {
                ligand_str : {"colour_mode": "COLOUR-BY-CHAIN-AND-DICTIONARY",
                    "bonds_width": 0.10, "atom_radius_to_bond_width_ratio": 1.2},
                imol_fofc_str: {"style": "lines", "map_radius": map_radius,
                    "map_contour_level": -fofc_contour,
                    "map_line_width": 0.01, "map_colour": [0.9, 0.2, 0.2]},
                imol_fofc_copy_str: {"style": "lines", "map_radius": map_radius,
                    "map_contour_level": fofc_contour,
                    "map_line_width": 0.01, "map_colour": [0.2, 0.9, 0.2]}
            }

        mtz_render_info = {
                ligand_str : {"colour_mode": "COLOUR-BY-CHAIN-AND-DICTIONARY",
                    "bonds_width": 0.10, "atom_radius_to_bond_width_ratio": 1.2},
                imol_mtz_str: {"style": "lines", "map_radius": map_radius,
                    "map_contour_level": mtz_contour,
                    "map_line_width": 0.01, "map_colour": [0, 0, 1]}
            }

        clash_render_info = {
            ligand_str : {"colour_mode": "COLOUR-BY-CHAIN-AND-DICTIONARY", 
                        "bonds_width": 0.2, "atom_radius_to_bond_width_ratio": 1.3}, 
            clash_mol_str : {"colour_mode": "COLOUR-BY-CHAIN-AND-DICTIONARY",
                "bonds_width": 0.10, "atom_radius_to_bond_width_ratio": 1.2},
            imol_event_map_str: {"style": "lines", "map_radius": map_radius,
                                "map_line_width": 0.01, "map_colour": [1, 0.65, 0],
                                "map_contour_level": contour_level}
        }



        to_render = {
            "event_map" : {"map_render": event_render_info, "name": f"{self.thumbnail_path}/eventmap/{self.dtag}_eventmap"},
            "fofc" : {"map_render": fofc_render_info, "name": f"{self.thumbnail_path}/fofc/{self.dtag}_fofc"},
            "overlay_event_fofc" : {"map_render": event_fofc_render_info, "name": f"{self.thumbnail_path}/overlay_eventmap_fofc/{self.dtag}_overlay_eventmap_fofc"},
            "mtz" : {"map_render": mtz_render_info, "name": f"{self.thumbnail_path}/mtz/{self.dtag}_mtz"},
            "clash" : {"map_render": clash_render_info, "name": f"{self.thumbnail_path}/clash/{self.dtag}_clash"}
        }

        movies = ["eventmap", "fofc", "overlay_eventmap_fofc", "mtz", "clash"]

        # if clash:


        # to_render["clash"] = {"map_render": clash_render_info, "name": f"{self.thumbnail_path}/clash/{self.dtag}_clash"}

        # movies.append("clash")


        for movie in movies:
            os.makedirs(f"{self.thumbnail_path}/{movie}", exist_ok= True)


        contour_steps = np.concatenate([
            np.arange(0.4, 3.01, 0.2),
            np.arange(3.0, 0.39, -0.2)
        ])
        contour_steps = np.round(contour_steps, 1)

        # generate scale bar images
        os.makedirs(f"{self.thumbnail_path}/scale_bar", exist_ok=True)
        for step in contour_steps:
            print(f"step: {step}")

            self.generate_scale_bar(step)

        # generate scale bar for fofc map
        self.generate_scale_bar(3, True)


        theta = math.radians(amp_deg) * math.sin(2.0 * math.pi * 0 / N)
        ct = math.cos(theta)
        st = math.sin(theta)
        d = [e0[k]*ct + e1xe0[k]*st for k in range(3)]        # rotate e0 about up=e1
        pos = [C[k] - d[k] * dist for k in range(3)]
        # event and mtz map contouring movie
        for map_name in ["event_map", "mtz", "clash"]:
            render_info["molecules"] = to_render[map_name]["map_render"]
            if map_name == "clash" and clash_diameter != -1:
                ortho_h = clash_diameter * 1.5
            else:
                ortho_h = map_diameter * 1.2
            # render_info["centre"] = C
            render_info["camera"] = {"position": pos, "direction": d, "up": e1, "height": ortho_h}
            for i in range(len(contour_steps)):
                print(f"map name: {map_name}")
                print(f"sigma: {contour_steps[i]}")
                if map_name == "event_map":
                    event_render_info[imol_event_map_str]["map_contour_level"] = contour_steps[i] * rmsd_map / (1 - self.events_yaml[event_id]["Build"]["BDC"])
                    print(f"contour level: {event_render_info[imol_event_map_str]["map_contour_level"]}")
                elif map_name == "clash":
                    clash_render_info[imol_event_map_str]["map_contour_level"] = contour_steps[i] * rmsd_map / (1 - self.events_yaml[event_id]["Build"]["BDC"])       
                    print(f"contour level: {clash_render_info[imol_event_map_str]["map_contour_level"]}")
                else:
                    mtz_render_info[imol_mtz_str]["map_contour_level"] = contour_steps[i] * chapi.get_map_rmsd_approx(imol_mtz)
                    print(f"contour level: {mtz_render_info[imol_mtz_str]["map_contour_level"]}")
                render_info["output_file_stub"] = f"{to_render[map_name]["name"]}_contour_{i:04d}"
                render_json = json.dumps(render_info)
                chapi.ray_trace_image(render_json)

                print(f"filename: {to_render[map_name]['name']}_contour_{i:04d}")
                with Image(filename = f"{to_render[map_name]['name']}_contour_{i:04d}.png") as img1:
                    with Image(filename = f"{self.thumbnail_path}/scale_bar/scale_{contour_steps[i]}.png") as img2:
                        with img1 as combined:
                            combined.sequence.append(img2)
                            combined.smush()
                            combined.save(filename = f"{to_render[map_name]["name"]}_contour_{i:04d}.png")


        for map, data in to_render.items():
            if map == "event_map":
                mesh = chapi.get_map_contours_mesh(imol_event_map, C[0], C[1], C[2], map_radius, data["map_render"][imol_event_map_str]["map_contour_level"])
                mesh_count = len(mesh.triangles)
            elif map == "mtz":
                mesh = chapi.get_map_contours_mesh(imol_mtz, C[0], C[1], C[2], map_radius, data["map_render"][imol_mtz_str]["map_contour_level"])
                mesh_count = len(mesh.triangles)
            elif map == "fofc":
                mesh1 = chapi.get_map_contours_mesh(imol_fofc, C[0], C[1], C[2], map_radius, data["map_render"][imol_fofc_str]["map_contour_level"])
                mesh2 = chapi.get_map_contours_mesh(imol_fofc_copy, C[0], C[1], C[2], map_radius, data["map_render"][imol_fofc_copy_str]["map_contour_level"])
                mesh_count = len(mesh1.triangles) + len(mesh2.triangles)
            else:
                mesh_count = 500
            print(map)
            for i in range(N):
                theta = math.radians(amp_deg) * math.sin(2.0 * math.pi * i / N)
                ct = math.cos(theta)
                st = math.sin(theta)
                d = [e0[k]*ct + e1xe0[k]*st for k in range(3)]        # rotate e0 about up=e1
                pos = [C[k] - d[k] * dist for k in range(3)]
                render_info["molecules"] = data["map_render"]
                render_info["output_file_stub"] = f"{data["name"]}_ligand_rock_{i:04d}"
                if map == "clash" and clash_diameter != -1:
                    ortho_h = clash_diameter * 1.5
                    # render_info["centre"] = clash_coords
                else:
                    ortho_h = map_diameter * 1.2
                    # render_info["centre"] = C
                render_info["camera"] = {"position": pos, "direction": d, "up": e1, "height": ortho_h}
                render_json = json.dumps(render_info)
                chapi.ray_trace_image(render_json)
          


                with Image(filename=f"{data["name"]}_ligand_rock_{i:04d}.png") as img1:
                    if map == "event_map" or map == "clash":
                        img2 = Image(filename= f"{self.thumbnail_path}/scale_bar/scale_2.0.png")
                    elif map == "mtz": 
                        img2 = Image(filename= f"{self.thumbnail_path}/scale_bar/scale_1.0.png")
                    elif map == "fofc":
                        img2 = Image(filename= f"{self.thumbnail_path}/scale_bar/fofc_bar.png")
                    else:    
                        img2 = Image(width= 80, height= 500, background= "white")
                    with img2:
                        if map == "overlay_event_fofc":
                            with Drawing() as draw:
                                draw.font_size = 12
                                draw.text(5, 400, "Event: 2 \u03C3 \n(yellow)\n2FoFc: 1 \u03C3 \n(blue)\nFoFc: \u00B1 3 \u03C3 \n(red/green)")
                                draw(img2)
                        with img1 as combined:
                            combined.sequence.append(img2)
                            combined.smush()
                            combined.save(filename=f"{data["name"]}_ligand_rock_{i:04d}.png")
                if mesh_count < 500:
                    print("##################################")
                    print("entered triangles test")
                    print(f"Number of triangles: {mesh_count}")
                    mesh_count = 500
                    break 
                else:
                    print("##################################")
                    print("I failed triangle count!!!!!!!!!!!!!!!!!!!!!!!!!!!")
                    print(f"Number of triangles: {mesh_count}")









        molecules = [ligand, imol_event_map, imol_mtz, imol_fofc, imol_fofc_copy]
        for molecule in molecules:
            chapi.close_molecule(molecule)

        chapi.ray_trace_shutdown()


        # Create GIF
        for movie in movies:
            print(movie)
            filenames = sorted([f.name for f in os.scandir(f"{self.thumbnail_path}/{movie}") if f.is_file() 
                        and movie in f.name and "ligand_rock" in f.name and os.path.splitext(f.path)[1] == '.png'])
            if len(filenames) > 1:
                with Image() as wand:
                    for image in filenames:
                        with Image(filename=f"{self.thumbnail_path}/{movie}/{image}") as frame:
                            wand.sequence.append(frame)
                            # frame.delay(0.5)
                        wand.type = "optimize"
                        data_info[f"{movie}_gif"] = f"{movie}_event_{event_id}.gif"
                        wand.save(filename=f"{self.thumbnail_path}/event_{event_id}/{data_info[f"{movie}_gif"]}")

            data_info[f"{movie}_thumbnail"] = f"{self.dtag}_{movie}_event_{event_id}.png"
            os.rename(f"{self.thumbnail_path}/{movie}/{self.dtag}_{movie}_ligand_rock_0000.png", f"{self.thumbnail_path}/event_{event_id}/{data_info[f"{movie}_thumbnail"]}")
            if movie == "eventmap" or movie == "mtz" or movie == "clash":
                filenames = sorted([f.name for f in os.scandir(f"{self.thumbnail_path}/{movie}") if f.is_file() 
                    and movie in f.name and "contour" in f.name and os.path.splitext(f.path)[1] == '.png'])
                with Image() as wand:
                    for image in filenames:
                        with Image(filename=f"{self.thumbnail_path}/{movie}/{image}") as frame:
                            wand.sequence.append(frame)
                            # frame.delay(0.5)
                        wand.type = "optimize"
                        data_info[f"{movie}_contour_gif"] = f"{movie}_contour_event_{event_id}.gif"
                        wand.save(filename=f"{self.thumbnail_path}/event_{event_id}/{data_info[f"{movie}_contour_gif"]}")

            shutil.rmtree(f"{self.thumbnail_path}/{movie}")
        shutil.rmtree(f"{self.thumbnail_path}/scale_bar")

        with open(f"{self.thumbnail_path}/event_{event_id}/thumbnail_info.json", "w") as f:
            json.dump(data_info, f)



def main():
    parser = argparse.ArgumentParser(description='')
    parser.add_argument('--pandda_path', help='Path to pandda directory')
    parser.add_argument('--dtag', help='Dataset name')

    args = parser.parse_args()

    pandda_path = str(args.pandda_path)
    dtag = str(args.dtag)

    thumbnails = Thumbnails(pandda_path, dtag)
    thumbnails.get_pandda_files()
    for event in thumbnails.events_list:
        thumbnails.generate_thumbnails(event)

if __name__ == "__main__":
    main()


