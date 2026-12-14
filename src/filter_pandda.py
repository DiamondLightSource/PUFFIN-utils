import argparse
from biopandas.pdb import PandasPdb
import pandas as pd
import math
import os
import yaml
import numpy as np
import datetime
import logging


class Distances():
    """Calculating distances of events from residues and filtering based on the distance."""

    def __init__(self, pandda_path):
        """
        Args:
            pandda_path (str): path to PanDDA directory
        """
        self.pandda_path = pandda_path

    def get_ca_coordinates(self, dtag):
        """
        Reads a PDB file and returns a pandas dataframe of the alpha carbons
        
        Args:
            dtag (str): dataset identifier
        
        Returns:
            dataframe: alpha carbon information from PDB file
        """
        pdb = PandasPdb().read_pdb(os.path.join(self.pandda_path, "processed_datasets", dtag, f"{dtag}-pandda-input.pdb"))
        alpha_carbons = pdb.df["ATOM"].loc[(pdb.df["ATOM"]["record_name"] == "ATOM") & (pdb.df["ATOM"]["atom_name"] == "CA")]
        alpha_carbons["dtag"] = dtag
        return alpha_carbons

    def calculate_distances(self, event_dataframe, residue_list, dtag):
        """
        Calculates the l2 distance between events in the event dataframe and residues within 
        the residue list using the coordinates of the alpha carbons from the pandda-input pdb file.
        Returns a dataframe of events for the input dataset with calculated distances from residues of interest.
        
        Args:
            event_dataframe (dataframe): dataframe of pandda events
            residue_list (list): list of residues to calculate distances for
            dtag (str): dataset identifier
        
        Returns:
            dataframe: PanDDA events with distances to specified residues
        """
        pdb_dataframe = self.get_ca_coordinates(dtag)
        filtered_pdb = pdb_dataframe.loc[pdb_dataframe["residue_number"].isin(residue_list)]
        filtered_events = event_dataframe.loc[event_dataframe["dtag"] == dtag]
        merge = pd.merge(filtered_events, filtered_pdb, on="dtag", how= "right")
        merge["l2_distance"] = merge.apply(lambda x: math.dist([x["x"], x["y"], x["z"]],[x["x_coord"], x["y_coord"], x["z_coord"]]), 1)
        return merge
        
    
    def get_event_distances(self, event_dataframe, residue_list, distance, chains=[]):
        """
        Calculates l2 distances between events and residues of interest and filters for those 
        within a user provided distance for all events in the event_dataframe. Returns a dataframe 
        of filtered events.

        Args:
            event_dataframe (dataframe): dataframe of pandda events
            residue_list (list): list of residues of interest
            distance (integer): distance in Angstroms
        
        Returns:
            dataframe: filtered dataframe of PanDDA events
        """
        event_distances = pd.DataFrame()
        dtag_list = list(set(event_dataframe["dtag"].tolist()))
        for dtag in dtag_list:
            temp_df = self.calculate_distances(event_dataframe, residue_list, dtag)
            event_distances = pd.concat([event_distances, temp_df])

        filtered_events = event_distances.loc[event_distances["l2_distance"] <= distance]
        
        if chains:
            filtered_events = filtered_events.loc[filtered_events["chain_id"].isin(chains)]

        list_columns = ["l2_distance", "residue_name", "residue_number", "alt_loc", "chain_id"]
        filtered_events.to_csv(f"{self.pandda_path}/analyses/erin_script_test_interim_events.csv")
        filtered_events = filtered_events.groupby(["dtag", "event_idx"]).agg({
            column: (list if column in list_columns else "first")
                for column in filtered_events.columns if column not in ["dtag", "event_idx"]
        }).reset_index()
        filtered_events = filtered_events.drop(["record_name", "atom_number", "blank_1", "atom_name", 
                                              "blank_2", "insertion", "blank_3", "x_coord", 
                                              "y_coord", "z_coord", "occupancy", "b_factor", "blank_4", "segment_id", 
                                              "element_symbol", "charge", "line_idx"], axis = 1)
        return filtered_events



class Build_score():
    """Retrieving build scores and appending to the event data"""

    def __init__(self, pandda_path):
        """
        Args:
            pandda_path (str): path to PanDDA directory
        """
        self.pandda_path = pandda_path
    
    def get_build_scores(self, dtag):
        """
        Retrieves build and event scores from events.yaml. Returns dataframe of buildscore
        
        Args:
            dtag (str): dataset identifier
        
        Returns:
            dataframe: dataframe containing event_idx, build_score and dtag
        """
        with open(os.path.join(self.pandda_path, "processed_datasets", dtag, "events.yaml")) as f:
            processed_data = yaml.full_load(f)
        build_score = []
        for key in processed_data.keys():
            d1 = {"event_idx": key, "build_score": processed_data[key]["Build"]["Build Score"], "event_score": processed_data[key]["Score"], "dtag": dtag}
            build_score.append(d1)
        build_score_df = pd.DataFrame(build_score)
        return build_score_df
    
    def add_build_scores(self, events_dataframe):
        """
        Adds build and event scores to the events_dataframe. Returns dataframe of events with build scores appended.

        Args:
            events_dataframe (dataframe): dataframe of pandda events
        
        Returns:
            dataframe: merged dataframe of PanDDA events and build scores
        """
        df = pd.DataFrame()
        for dtag in list(set(events_dataframe["dtag"].tolist())):
            temp_df = self.get_build_scores(dtag)
            df = pd.concat([df, temp_df])
        merge = pd.merge(events_dataframe, df, on = ["dtag", "event_idx"], how = "left")
        return merge
    
    
        



def main():
    parser = argparse.ArgumentParser(description='Filter PanDDA2 events based on distance to site of interest and/or event score, build score, dtag (dataset id)')

    parser.add_argument('--pandda_path', help='Path to PanDDA2 directory')
    parser.add_argument('--residue_nums', nargs='+', type= int, help='Residue numbers of interest. Provide a space separated list of residue numbers.')
    parser.add_argument('--distance', type= int, default= 10, help='Distance from residues of interest, default: 10 Angstrom')
    parser.add_argument('--event_score', type= float, help='Threshold for event score as a decimal')
    parser.add_argument('--build_score', type= float, help='Threshold for build score as a decimal')
    parser.add_argument('--sort', type= str, choices= ["event_score", "build_score", "dtag"], help='Value to sort results by, either event_score, build_score or dtag (dataset id)')
    parser.add_argument('--dtags', nargs='+', type=str, help='List of datasets to filter on. Provide a space separated list of dtags (dataset ids).')
    parser.add_argument('--chains', nargs='+', type=str, help='List of chains to calculate residue distances. Provide a space separated list of chain ids.')
    parser.add_argument('--exclude', action="store_true", help='Excludes events meeting filtering criteria')
    parser.add_argument('--siteID_sort', action="store_true", help='Sorts results first by siteID, not compatible with dtag sorting')
    # TODO: Make an option to provide a yaml of dataset: event_id so can provide more specific filtering if needed



    args = parser.parse_args()

    pandda_path = str(args.pandda_path)
    residue_nums = args.residue_nums
    distance = args.distance
    event_score = args.event_score
    build_score = args.build_score
    sort_method = args.sort
    dtag_list = args.dtags
    chains = args.chains
    exclude = args.exclude
    site_id_sort = args.siteID_sort

    args_info = {
        "pandda_path": pandda_path
    }

    if exclude:
        args_info["Exclude"] = exclude

    events_dataframe = pd.read_csv(os.path.join(pandda_path, "analyses/pandda_analyse_events.csv"))

    build = Build_score(pandda_path)
    events_dataframe = build.add_build_scores(events_dataframe)

    if dtag_list:
        args_info["dtags"] = dtag_list
        if exclude:
            events_dataframe = events_dataframe.loc[~events_dataframe["dtag"].isin(dtag_list)]
        else:
            events_dataframe = events_dataframe.loc[events_dataframe["dtag"].isin(dtag_list)]


    if event_score:
        args_info["event_score"] = event_score
        if exclude:
            events_dataframe = events_dataframe.loc[events_dataframe["event_score"] < event_score]
        else:
            events_dataframe = events_dataframe.loc[events_dataframe["event_score"] >= event_score]
    

    if build_score:
        args_info["build_score"] = build_score
        if exclude:
            events_dataframe = events_dataframe.loc[events_dataframe["build_score"] < build_score]
        else:
            events_dataframe = events_dataframe.loc[events_dataframe["build_score"] >= build_score]


    if residue_nums:
        args_info["residues"] = residue_nums
        args_info["distance"] = f"{distance} Angstroms"
        distances = Distances(pandda_path)
        if exclude:
            if chains:
                exclude_df = distances.get_event_distances(events_dataframe, residue_nums, distance, chains)
            else:
                exclude_df = distances.get_event_distances(events_dataframe, residue_nums, distance)
            events_dataframe = pd.merge(events_dataframe, exclude_df, how='left', indicator=True)
            events_dataframe = events_dataframe.loc[events_dataframe["_merge"] == "left_only"]
            events_dataframe = events_dataframe.drop(["alt_loc", "residue_name", "chain_id", "residue_number", "l2_distance", "_merge"], axis = 1)
        else:
            if chains:
                events_dataframe = distances.get_event_distances(events_dataframe, residue_nums, distance, chains)
            else:
                events_dataframe = distances.get_event_distances(events_dataframe, residue_nums, distance)


    events_dataframe = events_dataframe.drop(["Unnamed: 0"], axis = 1)

    if sort_method:
        args_info["sort_method"] = sort_method
        if sort_method == "dtag":
            args_info["siteID_sorting"] = False
        else:
            args_info["siteID_sorting"] = site_id_sort #This is because of dtag sorting, a bit messy, TODO: tidy
    
    if sort_method == "event_score":
        if site_id_sort:
            events_dataframe = events_dataframe.sort_values(by=["site_idx", "event_score"], ascending= [True, False])
        else:
            events_dataframe = events_dataframe.sort_values(by=["event_score"], ascending= [False])
    elif sort_method == "build_score":
        if site_id_sort:
            events_dataframe = events_dataframe.sort_values(by=["site_idx", "build_score"], ascending= [True, False])
        else:
            events_dataframe = events_dataframe.sort_values(by=["build_score"], ascending= [False])
    elif sort_method == "dtag":
        events_dataframe = events_dataframe.sort_values(by=["dtag", "event_idx"], ascending=[True, True])
    
    # Filter sites csv
    sites_dataframe = pd.read_csv(os.path.join(pandda_path, "analyses/pandda_analyse_sites.csv"))
    filtered_site_list = events_dataframe["site_idx"].tolist()
    sites_dataframe = sites_dataframe.loc[sites_dataframe["site_idx"].isin(filtered_site_list)]
    sites_dataframe = sites_dataframe.drop(["Unnamed: 0"], axis = 1)


    # Create symlinked pandda directory
    x = datetime.datetime.now()
    new_dir = f"{pandda_path}/filtered_pandda_results_{x.strftime("%Y%m%d_%H%M%S")}"
    os.makedirs(new_dir)

    with open(os.path.join(new_dir, 'filtering_paramters.yaml'), 'w') as f:
        yaml.dump(args_info, f)

    if os.path.exists(f"{pandda_path}/builds"):
        os.symlink(f"{pandda_path}/builds", f"{new_dir}/builds", target_is_directory=True)
    else:
        logging.info(f"Build directory not detected in {pandda_path}")
    os.symlink(f"{pandda_path}/processed_datasets", f"{new_dir}/processed_datasets", target_is_directory=True)
    os.symlink(f"{pandda_path}/input.yaml", f"{new_dir}/input.yaml", target_is_directory=False)
    os.makedirs(f"{new_dir}/analyses")
    os.makedirs(f"{new_dir}/analyses/html_summaries")

    events_dataframe.to_csv(os.path.join(new_dir, "analyses/pandda_analyse_events.csv"), index= False)
    sites_dataframe.to_csv(os.path.join(new_dir, "analyses/pandda_analyse_sites.csv"))

if __name__ == "__main__":
    main()
