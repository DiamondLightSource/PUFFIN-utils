import argparse
from biopandas.pdb import PandasPdb
import pandas as pd
import math
import os


class Distances():
    def __init__(self, pandda_path):
        self.pandda_path = pandda_path

    def get_ca_coordinates(self, dtag):
        pdb = PandasPdb().read_pdb(os.path.join(self.pandda_path, "processed_datasets", dtag, f"{dtag}-pandda-input.pdb"))
        alpha_carbons = pdb.df["ATOM"].loc[(pdb.df["ATOM"]["record_name"] == "ATOM") & (pdb.df["ATOM"]["atom_name"] == "CA")]
        alpha_carbons["dtag"] = dtag
        return alpha_carbons

    def calculate_distances(self, event_dataframe, residue_list, dtag):
        pdb_dataframe = self.get_ca_coordinates(dtag)
        filtered_pdb = pdb_dataframe.loc[pdb_dataframe["residue_number"].isin(residue_list)]
        filtered_events = event_dataframe.loc[event_dataframe["dtag"] == dtag]
        merge = pd.merge(filtered_events, filtered_pdb, on="dtag", how= "right")
        merge["l2_distance"] = merge.apply(lambda x: math.dist([x["x"], x["y"], x["z"]],[x["x_coord"], x["y_coord"], x["z_coord"]]), 1)
        return merge
    
    def get_event_distances(self, event_dataframe, residue_list, distance):
        event_distances = pd.DataFrame()
        dtag_list = list(set(event_dataframe["dtag"].tolist()))
        for dtag in dtag_list:
            temp_df = self.calculate_distances(event_dataframe, residue_list, dtag)
            event_distances = pd.concat([event_distances, temp_df])

        filtered_events = event_distances.loc[event_distances["l2_distance"] <= distance]
        filtered_events = filtered_events.drop(["record_name", "atom_number", "blank_1", "atom_name", 
                                              "alt_loc", "blank_2", "chain_id", "insertion", "blank_3", "x_coord", 
                                              "y_coord", "z_coord", "occupancy", "b_factor", "blank_4", "segment_id", 
                                              "element_symbol", "charge", "line_idx"], axis = 1)
        return filtered_events



def main():
    # #Defining arguments
    parser = argparse.ArgumentParser(description='Filter PanDDA2 events based distance to site of interest and/or event score')

    parser.add_argument('-pandda_path', help='Path to PanDDA2 directory')
    parser.add_argument('-residue_nums', nargs='+', type= int, help='Residue numbers of interest')
    parser.add_argument('-distance', type= int, default= 10, help='Distance from residues of interest')
    parser.add_argument('-score', type= float, help='Threshold for score')


    args = parser.parse_args()

    pandda_path = str(args.pandda_path)
    residue_nums = args.residue_nums
    distance = args.distance
    score = args.score

    events_dataframe = pd.read_csv(os.path.join(pandda_path, "analyses/pandda_analyse_events.csv"))

    if residue_nums:
        distances = Distances(pandda_path)
        events_dataframe = distances.get_event_distances(events_dataframe, residue_nums, distance)



    if score:
        events_dataframe = events_dataframe.loc[events_dataframe["z_peak"] >= score]
    

    events_dataframe = events_dataframe.drop(["Unnamed: 0"], axis = 1)
    events_dataframe = events_dataframe.sort_values(by=["event_idx", "z_peak"], ascending= [True, False])

    events_dataframe.to_csv(os.path.join(pandda_path, "analyses/filtered_pandda_analyse_events.csv"), index= False)


if __name__ == "__main__":
    main()
