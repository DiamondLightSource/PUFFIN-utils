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
import shutil
import gemmi
import sys

class Thumbnails():
    def __init__(self, pandda_path, dtag):
        self.pandda_path = pandda_path
        self.dtag = dtag
        self.dataset_path = os.path.join(pandda_path, "processed_datasets", dtag)
        self.thumbnail_path = os.path.join(self.dataset_path, "thumbnails")
    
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

    def generate_thumbnails(self, event_id):
        chapi = coot_headless_api.molecules_container_t(False)
        chapi.set_max_number_of_threads(4)
        chapi.ray_trace_init()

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
        # svg_string = chapi.get_svg_for_2d_ligand_environment_view(combined_mol[0], ligand_cid, add_key = True)
        # with open(f"{self.thumbnail_path}/flev.svg", "w") as f:
        #     f.write(svg_string)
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
        map_radius = 10 * math.sqrt(largest_ev) / 27.0
        map_diameter = chapi.get_molecule_diameter(ligand)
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
            "image_width": 1024,
            "image_height": 1024,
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

        to_render = {
            "event_map" : {"map_render": event_render_info, "name": f"{self.thumbnail_path}/eventmap/{self.dtag}_eventmap"},
            "fofc" : {"map_render": fofc_render_info, "name": f"{self.thumbnail_path}/fofc/{self.dtag}_fofc"},
            "overlay_event_fofc" : {"map_render": event_fofc_render_info, "name": f"{self.thumbnail_path}/overlay_eventmap_fofc/{self.dtag}_overlay_eventmap_fofc"},
            "mtz" : {"map_render": mtz_render_info, "name": f"{self.thumbnail_path}/mtz/{self.dtag}_mtz"}
        }

        
        os.makedirs(self.thumbnail_path, exist_ok=True)
        movies = ["eventmap", "fofc", "overlay_eventmap_fofc", "mtz"]
        for movie in movies:
            os.makedirs(f"{self.thumbnail_path}/{movie}", exist_ok= True)
        for map, data in to_render.items():
            print(map)
            for i in range(N):
                theta = math.radians(amp_deg) * math.sin(2.0 * math.pi * i / N)
                ct = math.cos(theta)
                st = math.sin(theta)
                d = [e0[k]*ct + e1xe0[k]*st for k in range(3)]        # rotate e0 about up=e1
                pos = [C[k] - d[k] * dist for k in range(3)]
                render_info["molecules"] = data["map_render"]
                render_info["output_file_stub"] = f"{data["name"]}_ligand_rock_{i:04d}"
                render_info["camera"] = {"position": pos, "direction": d, "up": e1, "height": ortho_h}
                render_json = json.dumps(render_info)
                chapi.ray_trace_image(render_json)


        contour_steps = np.concatenate([
            np.arange(0.4, 3.01, 0.2),
            np.arange(3.0, 0.39, -0.2)
        ])

        contour_steps = np.round(contour_steps, 1)
        theta = math.radians(amp_deg) * math.sin(2.0 * math.pi * 0 / N)
        ct = math.cos(theta)
        st = math.sin(theta)
        d = [e0[k]*ct + e1xe0[k]*st for k in range(3)]        # rotate e0 about up=e1
        pos = [C[k] - d[k] * dist for k in range(3)]
        # event and mtz map contouring movie
        for map_name in ["event_map", "mtz"]:
            render_info["molecules"] = to_render[map_name]["map_render"]
            render_info["camera"] = {"position": pos, "direction": d, "up": e1, "height": ortho_h}
            for i in range(len(contour_steps)):
                print(f"map name: {map_name}")
                print(f"sigma: {contour_steps[i]}")
                if map_name == "event_map":
                    event_render_info[imol_event_map_str]["map_contour_level"] = contour_steps[i] * rmsd_map / (1 - self.events_yaml[event_id]["Build"]["BDC"])
                    print(f"contour level: {event_render_info[imol_event_map_str]["map_contour_level"]}")
                else:
                    mtz_render_info[imol_mtz_str]["map_contour_level"] = contour_steps[i] * chapi.get_map_rmsd_approx(imol_mtz)
                    print(f"contour level: {mtz_render_info[imol_mtz_str]["map_contour_level"]}")
                render_info["output_file_stub"] = f"{to_render[map_name]["name"]}_contour_{i:04d}"
                render_json = json.dumps(render_info)
                chapi.ray_trace_image(render_json)





        molecules = [ligand, imol_event_map, imol_mtz, imol_fofc, imol_fofc_copy]
        for molecule in molecules:
            chapi.close_molecule(molecule)

        chapi.ray_trace_shutdown()


        # Create GIF
        os.makedirs(f"{self.thumbnail_path}/event_{event_id}", exist_ok=True)
        for movie in movies:
            print(movie)
            filenames = sorted([f.name for f in os.scandir(f"{self.thumbnail_path}/{movie}") if f.is_file() 
                        and movie in f.name and "ligand_rock" in f.name and os.path.splitext(f.path)[1] == '.png'])
            with Image() as wand:
                for image in filenames:
                    with Image(filename=f"{self.thumbnail_path}/{movie}/{image}") as frame:
                        wand.sequence.append(frame)
                        # frame.delay(0.5)
                    wand.type = "optimize"
                    wand.save(filename=f"{self.thumbnail_path}/event_{event_id}/{movie}_event_{event_id}.gif")

            os.rename(f"{self.thumbnail_path}/{movie}/{self.dtag}_{movie}_ligand_rock_0000.png", f"{self.thumbnail_path}/event_{event_id}/{self.dtag}_{movie}_event_{event_id}.png")
            if movie == "eventmap" or movie == "mtz":
                filenames = sorted([f.name for f in os.scandir(f"{self.thumbnail_path}/{movie}") if f.is_file() 
                    and movie in f.name and "contour" in f.name and os.path.splitext(f.path)[1] == '.png'])
                with Image() as wand:
                    for image in filenames:
                        with Image(filename=f"{self.thumbnail_path}/{movie}/{image}") as frame:
                            wand.sequence.append(frame)
                            # frame.delay(0.5)
                        wand.type = "optimize"
                        wand.save(filename=f"{self.thumbnail_path}/event_{event_id}/{movie}_contour_event_{event_id}.gif")

            shutil.rmtree(f"{self.thumbnail_path}/{movie}")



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


