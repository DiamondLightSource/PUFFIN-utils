import pandas as pd
import os
import yaml
import shutil



class Build_score():
    """Taken from filter script"""
    def __init__(self, pandda_path):
        self.pandda_path = pandda_path
    
    def get_build_scores(self, dtag):
        """
        Retrieves build scores from events.yaml. Returns dataframe of buildscore
        
        Parameters:
            dtag (str): dataset identifier
        
        Returns:
            dataframe: dataframe containing event_idx, build_score and dtag
        """
        with open(os.path.join(self.pandda_path, "processed_datasets", dtag, "events.yaml")) as f:
            processed_data = yaml.full_load(f)
        build_score = []
        for key in processed_data.keys():
            d1 = {"event_idx": key, "build_score": processed_data[key]["Build"]["Build Score"], "dtag": dtag}
            build_score.append(d1)
        build_score_df = pd.DataFrame(build_score)
        return build_score_df
    
    def add_build_scores(self, events_dataframe):
        """
        Adds build scores to the events_dataframe. Returns dataframe of events with build scores appended.

        Parameters:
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
    
    


folder_name = "react_test_dataset"
pandda_path = "xchem_pandda_test2"
data = pd.read_csv("xchem_pandda_test2/analyses/pandda_analyse_events.csv")
data = data[["dtag", "event_idx", "site_idx", "z_peak", "r_free", "r_work", "analysed_resolution"]]

build = Build_score(pandda_path)
data = build.add_build_scores(data)

data["event_thumbnail"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/{x["dtag"]}_eventmap_event_{x["event_idx"]}.png", 1)
data["event_gif"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/eventmap_event_{x["event_idx"]}.gif", 1)
data["fofc_thumbnail"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/{x["dtag"]}_fofc_event_{x["event_idx"]}.png", 1)
data["fofc_gif"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/fofc_event_{x["event_idx"]}.gif", 1)
data["mtz_thumbnail"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/{x["dtag"]}_mtz_event_{x["event_idx"]}.png", 1)
data["mtz_gif"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/mtz_event_{x["event_idx"]}.gif", 1)
data["overlay_thumbnail"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/{x["dtag"]}_overlay_eventmap_fofc_event_{x["event_idx"]}.png", 1)
data["overlay_gif"] = data.apply(lambda x: f"{folder_name}/{x["dtag"]}/event_{x["event_idx"]}/overlay_eventmap_fofc_event_{x["event_idx"]}.gif", 1)

data.to_json(orient="index", path_or_buf=f"{folder_name}/mappings.json")

os.makedirs(folder_name, exist_ok=True)
for dtag in list(set(data["dtag"].tolist())):
    print(dtag)
    dtag_dir = f"{folder_name}/{dtag}"
    os.makedirs(dtag_dir, exist_ok=True)
    shutil.copytree(f"{pandda_path}/processed_datasets/{dtag}/thumbnails", dtag_dir, dirs_exist_ok=True)