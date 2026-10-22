from shiny import App, ui, reactive, render
import io
import random
from datetime import date
import sys
from pathlib import Path
import pandas as pd
print("Python executable:", sys.executable)

# Selectize options that keep the typed search after an RNA is picked, so the dropdown
# stays on the matches instead of jumping back to the top of the full list. Runs in the
# browser only; the search is forgotten when it is cleared or the box loses focus.
KEEP_SEARCH_OPTIONS = {
    "onType": ui.js_eval("function (query) { this.keptQuery = query; }"),
    "onItemAdd": ui.js_eval(
        "function () { if (this.keptQuery) { this.setTextboxValue(this.keptQuery); this.refreshOptions(true); } }"
    ),
    "onBlur": ui.js_eval("function () { this.keptQuery = ''; }"),
}

# Dilutions available in each batch, shared by the batch selection on every tab
BATCH_DILUTIONS = {
    "1": {"2.5": "2.5%", "5": "5%", "ALL": "All"},
    "2": {"5": "5%", "10": "10%", "ALL": "All"},
}

def batch_selection_panel(prefix):
    """Batch -> dilution -> sample selection; the server side is batch_selection(prefix, ...)."""
    return ui.panel_well(
        ui.h4("Batch selection"),
        ui.input_radio_buttons(
            f"{prefix}_batch",
            "Select batch:",
            choices={"1": "Batch 1", "2": "Batch 2"},
            selected=[],  # nothing selected until the user picks
            inline=True
        ),
        # Dilution appears once a batch is chosen, sample once a dilution is
        ui.output_ui(f"{prefix}_dilution_ui"),
        ui.output_ui(f"{prefix}_sample_ui"),
        class_="batch-selection",
    )

app_ui = ui.page_fluid(
    ui.tags.style("""
        body {
            font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", "Helvetica Neue",
            "Inter", "Roboto", "Arial", sans-serif;
        }
        h3, h4 {
            font-weight: 600;
        }
        .btn-primary {
            font-size: 16px;
            font-weight: 500;
        }
        .well {
        background-color: #F2F7FC;
        border-radius: 10px;
        border: 1px solid #ddd;
        box-shadow: 0 1px 3px rgba(0,0,0,0.1);
    }
        /* While loading, give results areas a real box (Shiny makes non-empty ui
           outputs display:contents) with room for the spinner */
        #heatmap_panels.recalculating, #bindcompare_output.recalculating,
        #rna_explore_output.recalculating {
            display: block;
            position: relative;
            min-height: 200px;
        }
        /* Shiny hides spinners on ui outputs by default; show them on the results
           areas, pinned near the top so they stay visible above old results */
        #heatmap_panels.recalculating::after, #bindcompare_output.recalculating::after,
        #rna_explore_output.recalculating::after {
            display: block;
            top: 40px;
            bottom: auto;
        }
        /* Only the results areas get the spinner: hide it (and the room Shiny reserves
           for it) on every other output, e.g. batch warnings and RNA lists */
        .recalculating:not(#heatmap_panels):not(#bindcompare_output):not(#rna_explore_output)::after {
            display: none;
        }
        .recalculating:not(#heatmap_panels):not(#bindcompare_output):not(#rna_explore_output) {
            min-height: 0;
        }
        /* Batch selection (all tabs): each option (radio dot plus label) gets an equal
           slice of the shaded box and is centered in it, so two options split it in
           halves and three in thirds. Each row spans the full box (undoing its 1rem
           padding and 1px border). */
        .batch-selection .shiny-options-group {
            display: grid;
            grid-auto-flow: column;
            grid-auto-columns: minmax(0, 1fr);  /* one equal slice per option */
            column-gap: 0;  /* the theme adds a gap that would make the slices unequal */
            justify-items: center;
            margin: 0 calc(-1rem - 1px);
        }
        .batch-selection .radio-inline {
            margin: 0;
        }
    """),
    ui.busy_indicators.options(
        spinner_type=Path(__file__).parent / "img" / "fly_spinner.svg",
        spinner_size="100px",
        spinner_delay="300ms",
    ),
    ui.navset_tab(  
# --- Tab A: Welcome ---
        ui.nav_panel(
            "Getting Started",
            ui.br(),
            ui.h1("Welcome to Fly-SPRITE!"),
            ui.div(
                ui.tags.img(
                    # Cropped copy of Fly-SPRITE_logo_v2.png with the empty transparent margin trimmed
                    src="img/Fly-SPRITE_logo_v2_cropped.png",
                    style="width:478px; max-width:100%; height:auto;",  # native width is 821px
                ),
                style="text-align:center;"
            ),
            ui.hr(),
            ui.panel_well(
                ui.h3("About"),
                # Methods figure on the left, text on the right; stacks on narrow screens
                ui.layout_columns(
                    ui.div(
                        ui.tags.img(
                            # Cropped copy of rd_sprite_methods.png with its built-in white border trimmed
                            src="img/rd_sprite_methods_cropped.png",
                            style="width:100%; max-width:700px; height:auto;",
                        ),
                        style="text-align:center",
                    ),
                    ui.div(
                        ui.p("Welcome to Fly-SPRITE! This is an interactive tool for the ", ui.em("Drosophila "),
                             "community to interact with the RD-SPRITE libraries generated by the ", 
                             ui.a("Larschan lab", href="https://www.larschanlab.com/", target="_blank")," at Brown University."),
                        ui.p("Here, we provide our RD-SPRITE libraries in this interactive tool to facilitate community use of this data.",
                             " Please consult the instructions on each tab for more information on the methods used to generate each graphic and for ",
                             "advice on reasonable interpretation of results."),
                        ui.p("This data was generated using the RD-SPRITE technique developed by ", ui.a("Quinodoz et al. 2021.", href="https://doi.org/10.1016/j.cell.2021.10.014", target="_blank"),
                             " RD-SPRITE uses a split-and-pool barcoding scheme to identify groups of cellular RNAs and genomic DNA loci that interact with each other to form complexes, known here as 'clusters.' ",
                             "By analyzing these clusters, we can better understand how the three-dimensional conformation of the ", ui.em("Drosophila "),
                             "genome impacts cellular processes and shapes functional processes.") ,
                        ui.br(),
                        ui.p("Find our manuscript ", ui.a("here", href="https://www.biorxiv.org/content/10.64898/2026.08.02.742296v1", target="_blank"),
                             " for more information about all experimental and computational materials and methods."),
                        ui.p(
                            "This RD-SPRITE data was processed using the processing pipeline found ",
                            ui.a("here", href="https://github.com/GuttmanLab/sprite2.0-pipeline", target="_blank"),
                            ". To see the source files for this app, the cluster files it queries, or any plotting scripts, please see our ",
                            ui.a("GitHub repo.", href="https://github.com/mcarls10/RD-SPRITE-Shiny", target="_blank"),
                        ),
                        # Auto margins vertically center the text beside the figure
                        # (layout_columns cells are column flex containers)
                        style="margin-top:auto; margin-bottom:auto; font-size:18px;",
                    ),
                    col_widths=(5, 7),
                    style="padding: 0 32px;",
                ),
            ),
            ui.br(),
            ui.panel_well(
                ui.h3("How to use this tool"),
                ui.div(
                    ui.h4("Data", style="margin-top:24px;"),
                    ui.p("This RD-SPRITE data was generated in two different batches, at various dilutions, and in different cell types. ",
                         "We generally recommend Batch 1 samples for analysis but have provided all gathered data as a resource."),
                    ui.tags.ul(
                        ui.tags.li(ui.strong("Sex"),": These libraries use Kc samples as the karyotypically female cell line and S2 cells as the male samples.",
                                   " Both cell lines are of hemocyte lineage and are well established models for sex-specificity in the field."),
                        ui.tags.li(ui.strong("Dilution"),": Libraries were prepared at two different dilutions within each batch while optimizing library preparation. ",
                                   "These represent different volumes derived from the same samples, and can thus be combined as technical replicates by selecting the 'ALL' labels in each cell type."),
                        ui.tags.li(ui.strong("Batch"),": Our data was generated in two batches. The first set of samples, Batch 1, has high read coverage of RNAs but limited pulldown of DNA. ",
                                   "The second batch, Batch 2, contains more DNA, but fewer overall samples. Figures for our manuscript were generated with Batch 1 2.5% data. ",
                                   "See Supplemental Figure 4 in our manuscript for more QC information about each batch."), #derive from different bioreps, not comparable, different crosslinked etc etc
                    ),

                    ui.p("Fly-SPRITE contains three main tabs: RNA-RNA Contacts, RNA-DNA Contacts, and the RNA Exploration tab."),

                    ui.h4("RNA-RNA Contacts", style="margin-top:24px;"),
                    ui.p("What RNA-RNA interactions are occuring within and between sexes?"),
                    ui.tags.ul(
                        ui.tags.li("Choose a batch, dilution, and sample (female, male, or differential), then your RNAs of interest."),
                        ui.tags.li("Generates individual RNA-RNA contact matrices for each sample of interest."),
                        ui.tags.li("Applies LOESS normalization to remove per-sample bias and generate a differential heatmap."),
                    ),

                    ui.h4("RNA-DNA Contacts", style="margin-top:24px;"),
                    ui.p("To what extent to pairs of RNAs co-localize along DNA?"),
                    ui.tags.ul(
                        ui.tags.li("Choose a batch, dilution, and sample (female or male), then your RNAs of interest."),
                        ui.tags.li("Applies ",
                            ui.a("BindCompare", href="https://academic.oup.com/bioinformatics/article/40/11/btae668/7888885", target="_blank"),
                            " (Mahableshwarkar et al. 2024) to quantify how similarly RNAs of interest are localized on the DNA."),
                        ui.tags.li("Returns pairwise overlap binding frequencies indicating formation of RNA hubs along the genome."),
                    ),

                    ui.h4("RNA Exploration", style="margin-top:24px;"),
                    ui.p("What RNAs does my RNA of interest interact with in the RD-SPRITE data?"),
                    ui.tags.ul(
                        ui.tags.li("Choose a batch, dilution, and sample (female or male), then an RNA of interest."),
                        ui.tags.li("Browse top interactors with your RNA within our data."),
                        ui.tags.li("Find candidate interactions for exploration using other tabs of Fly-SPRITE."),                    ),
                    style="padding: 0 32px; font-size:18px;",
                ),
            ),
        ),

####################################  RNA ############################################   
        
    ui.nav_panel(
        "RNA-RNA Contacts",
        # Top instruction panel
        ui.br(),
        ui.panel_well(
            ui.h3("Instructions"),
            ui.p(
                "Use the controls below to choose a batch, a dilution, and a sample, then your RNAs of interest. "
                "Choose Female or Male for a single heatmap, or Differential to compare the male and female samples from the same batch and dilution. "
                "The list below only shows RNAs with at least 5 reads in at least one of the samples you've selected. "
                "In a differential, an RNA with fewer than 5 reads in one sample is left out of that sample's heatmap."
            ),
            ui.p(
                "Each RNA pair's co-occurrence count across all clusters in a sample goes through ICE normalization, which balances the matrix so every RNA's total contacts are equal. "
                "The result is plotted on a linear scale from 0 to that sample's own maximum, with rows and columns ordered by hierarchical clustering."
            ),
            ui.p(
                "The differential matrix compares the male and female ICE-normalized matrices, and calculates a log2 fold change for each pair found in both samples. "
                "Pairs found in only one sample are left the scale's neutral grey and marked with a dot in that sample's colour. "
                "LOESS then fits that fold change against average signal and subtracts the trend, removing depth and intensity bias; if there are too few pairs to fit, the median fold change is subtracted instead. "
            ),
            ui.p("Heatmaps and subtraction matrix will appear after processing."), 
            ui.p("We recommend samples from",
                 ui.strong(" Batch 1 "),
                 "for RNA-RNA contact matrices due to superior read depth. For more information about each dataset, please see the Getting Started tab and Supplemental Figure 4 from our ",
                 ui.a("manuscript.", href="https://www.biorxiv.org/content/10.64898/2026.08.02.742296v1", target="_blank"))
        ),

        ui.br(),
        ui.layout_columns(
            batch_selection_panel("rr"),
            ui.panel_well(
                ui.h4("RNA selection"),
                ui.output_ui("rna_select_ui"),
            )

        ),

        # Run Analysis button row
        ui.div(
            ui.input_action_button("run_rna_rna", "Run Analysis", class_="btn-primary"),
            style="text-align:center; margin-bottom: 1rem;"
        ),
        ui.output_ui("heatmap_panels")
    ),

####################################  DNA ############################################

        ui.nav_panel(
        "RNA-DNA Contacts",
        ui.br(),
        # Top instruction panel
        ui.panel_well(
            ui.h3("Instructions"),
            ui.p(
                "Use the controls below to choose a batch, a dilution, and a sample (female or male), then your RNAs of interest. "
                "Not every sample contains clusters for every RNA, so the list below will only populate with those found in the selected sample. "
            ),
            ui.p(
                    "This script uses ",
                    ui.a("BindCompare", href="https://academic.oup.com/bioinformatics/article/40/11/btae668/7888885", target="_blank"),
                    " (Mahableshwarkar et al.) to quantify co-localization of RNAs of interest on the DNA. "
                    "This script does not directly plot RNA-DNA contacts, but shows associations of DNA-binding patterns between groups of RNAs for hub discovery."
                    "For each pair of RNAs, the matrix shows what fraction of one RNA's DNA-contact bins the other RNA also contacts, from 0 to 1. "
                    "The resulting matrix is asymmetric depending on which sample is used as a reference."
                ),
            ui.p(
                "These results can be exported as a CSV for further analysis."
            ),
        ),

        # Control panel row (two columns, evenly split)
        ui.br(),
        ui.layout_columns(
            batch_selection_panel("dna"),
            ui.panel_well(
                ui.h4("RNA selection"),
                ui.output_ui("rna_select_dna_ui")    # <-- dynamically rendered input
            )
        ),

        # --- Run Analysis button row ---
        ui.div(
            ui.input_action_button("run_rna_dna", "Run Analysis", class_="btn-primary"),
            style="text-align:center; margin-bottom: 1rem;"
        ),

        # --- Dynamic output area (hidden until analysis completes) ---
        ui.output_ui("bindcompare_output"),
    ),

    ui.nav_panel(
    "RNA Exploration",
    ui.br(),
    # Top instruction panel
    ui.panel_well(
        ui.h3("Instructions"),
        ui.p(
            "Use the controls below to choose a batch, a dilution, and a sample (female or male), then one RNA of interest. "
            "The list below only shows RNAs with at least 5 reads in the selected sample."
        ),
        ui.p(
            "The chosen sample's clusters are filtered for those containing your RNA (or, for an \"(ALL)\" selection, any of its copies), "
            "and each other RNA is counted once per cluster it shares with it. "
            "The table lists the top 50 partners by raw cluster count, with no normalization. "
            "The RNA itself, its copies, all rRNAs, and repeat families (e.g. transposons) are excluded. "
            "A read annotated to two features (e.g. a snoRNA inside its host gene) counts for each, "
            "but a partner on the same read as your RNA only counts if another read in the cluster carries it."
        ),
        ui.p(
            "Use these results to find candidate interactions to explore further in the RNA-RNA and RNA-DNA tabs."
        ),
    ),

    # Control panel row (two columns, evenly split), matching the other tabs
    ui.br(),
    ui.layout_columns(
        batch_selection_panel("ex"),
        ui.panel_well(
            ui.h4("RNA selection"),
            ui.output_ui("rna_select_explore_ui"),
        ),
    ),

    # --- Run Analysis button row ---
    ui.div(
        ui.input_action_button("run_rna_explore", "Run Analysis", class_="btn-primary"),
        style="text-align:center; margin-bottom: 1rem;"
    ),

    # --- Dynamic output area ---
    ui.output_ui("rna_explore_output"),
),


        ui.nav_menu(
            "More info:",
            ui.nav_control(
                ui.a("Paper", href="https://www.biorxiv.org/content/10.64898/2026.08.02.742296v1", target="_blank")
            ),
            ui.nav_control(
                ui.a("Github", href="https://github.com/mcarls10/RD-SPRITE-Shiny", target="_blank")
            ),
        ),
        id="tab",  

    )  
)

def server(input, output, session):
    import os

    rna_dir = "./clusters"  # folder where your RNA .txt files are stored

    # Map batch names to file paths using rna_dir
    # Comments: RNAs in the filtered v2 list (>= 5 reads) / in the complete v2 list
    batch_to_file = {
        "Batch 1 Male (2.5)": os.path.join(rna_dir, "EXP1_S2_2_5_RNAs.txt"),     # 549 / 2371
        "Batch 1 Male (5)": os.path.join(rna_dir, "EXP1_S2_5_RNAs.txt"),         # 430 / 1786
        "Batch 1 Male (ALL)": os.path.join(rna_dir, "EXP1_S2_ALL_RNAs.txt"),     # 768 / 2939
        "Batch 1 Female (2.5)": os.path.join(rna_dir, "EXP1_KC_2_5_RNAs.txt"),   # 414 / 2210
        "Batch 1 Female (5)": os.path.join(rna_dir, "EXP1_KC_5_RNAs.txt"),       # 258 / 1113
        "Batch 1 Female (ALL)": os.path.join(rna_dir, "EXP1_KC_ALL_RNAs.txt"),   # 504 / 2545
        "Batch 2 Male (5)": os.path.join(rna_dir, "EXP2_S2_5_RNAs.txt"),         # 435 / 2487
        "Batch 2 Male (10)": os.path.join(rna_dir, "EXP2_S2_10_RNAs.txt"),       # 838 / 3638
        "Batch 2 Male (ALL)": os.path.join(rna_dir, "EXP2_S2_ALL_RNAs.txt"),     # 1141 / 4217
        "Batch 2 Female (5)": os.path.join(rna_dir, "EXP2_KC_5_RNAs.txt"),       # 270 / 1907
        "Batch 2 Female (10)": os.path.join(rna_dir, "EXP2_KC_10_RNAs.txt"),     # 231 / 1813
        "Batch 2 Female (ALL)": os.path.join(rna_dir, "EXP2_KC_ALL_RNAs.txt")    # 448 / 2750
    }

    def v2_lists(suffix):
        """Paths of the v2 lists in clusters/RNA_lists_v2 with this file suffix."""
        return {
            batch: os.path.join(rna_dir, "RNA_lists_v2", os.path.basename(path).replace("_RNAs.txt", suffix))
            for batch, path in batch_to_file.items()
        }

    # v2 RNA lists (the originals above are untouched):
    # complete lists built by clusters/extract_RNAs_v2.py
    batch_to_file_v2 = v2_lists("_RNAs_v2.txt")
    # the same lists with only RNAs having at least 5 reads, from clusters/filter_RNAs_v2.py
    batch_to_file_v2_min5 = v2_lists("_RNAs_v2_min5reads.txt")

    # RNA lists offered on the RNA-RNA tab. Set to batch_to_file_v2 for the complete
    # v2 lists, or batch_to_file for the original lists.
    rna_rna_lists = batch_to_file_v2_min5
    # RNA lists offered on the RNA Exploration tab (same choices as above)
    explore_lists = batch_to_file_v2_min5

    batch_to_file_dna = {
        "Batch 1 Male (2.5)": os.path.join(rna_dir, "EXP1_S2_2_5_RNA_DNA.txt"),
        "Batch 1 Male (5)": os.path.join(rna_dir, "EXP1_S2_5_RNA_DNA.txt"),
        "Batch 1 Male (ALL)": os.path.join(rna_dir, "EXP1_S2_ALL_RNA_DNA.txt"),
        "Batch 1 Female (2.5)": os.path.join(rna_dir, "EXP1_KC_2_5_RNA_DNA.txt"),
        "Batch 1 Female (5)": os.path.join(rna_dir, "EXP1_KC_5_RNA_DNA.txt"),
        "Batch 1 Female (ALL)": os.path.join(rna_dir, "EXP1_KC_ALL_RNA_DNA.txt"),
        "Batch 2 Male (5)": os.path.join(rna_dir, "EXP2_S2_5_RNA_DNA.txt"),
        "Batch 2 Male (10)": os.path.join(rna_dir, "EXP2_S2_10_RNA_DNA.txt"),
        "Batch 2 Male (ALL)": os.path.join(rna_dir, "EXP2_S2_ALL_RNA_DNA.txt"),
        "Batch 2 Female (5)": os.path.join(rna_dir, "EXP2_KC_5_RNA_DNA.txt"),
        "Batch 2 Female (10)": os.path.join(rna_dir, "EXP2_KC_10_RNA_DNA.txt"),
        "Batch 2 Female (ALL)": os.path.join(rna_dir, "EXP2_KC_ALL_RNA_DNA.txt")
    }

    # ---------------------------------------------
    # Batch selection (all tabs): batch -> dilution -> sample
    # ---------------------------------------------
    def current_value(input_id):
        """Value of an input that may not have been rendered yet."""
        return input[input_id]() if input_id in input else None

    def batch_selection(prefix, samples):
        """
        Server side of batch_selection_panel(prefix): shows the dilution choices once
        a batch is picked and the sample choices once a dilution is. Returns a reactive
        calc of the selected batch names, e.g. ["Batch 1 Male (5)"]; "Differential"
        gives the male and female batches, male first.
        """
        @output(id=f"{prefix}_dilution_ui")
        @render.ui
        def dilution_ui():
            batch = input[f"{prefix}_batch"]()
            if not batch:
                return None
            choices = BATCH_DILUTIONS[batch]
            # Keep the dilution when switching batch if the new batch has it (5 and All)
            with reactive.isolate():
                current = current_value(f"{prefix}_dilution")
            return ui.input_radio_buttons(
                f"{prefix}_dilution", "Select dilution:", choices=choices,
                selected=current if current in choices else [], inline=True,
            )

        @output(id=f"{prefix}_sample_ui")
        @render.ui
        def sample_ui():
            batch = input[f"{prefix}_batch"]()
            dilution = current_value(f"{prefix}_dilution")
            if not batch or dilution not in BATCH_DILUTIONS[batch]:
                return None
            with reactive.isolate():
                current = current_value(f"{prefix}_sample")
            return ui.input_radio_buttons(
                f"{prefix}_sample", "Select sample:", choices=samples,
                selected=current if current in samples else [], inline=True,
            )

        @reactive.Calc
        def selected_batches():
            batch = input[f"{prefix}_batch"]()
            dilution = current_value(f"{prefix}_dilution")
            sample = current_value(f"{prefix}_sample")
            if not batch or dilution not in BATCH_DILUTIONS[batch] or sample not in samples:
                return []
            sexes = ["Male", "Female"] if sample == "Differential" else [sample]
            return [f"Batch {batch} {sex} ({dilution})" for sex in sexes]

        return selected_batches

    rr_selected_batches = batch_selection("rr", ["Female", "Male", "Differential"])
    # RNA-DNA and RNA Exploration run on a single sample, so no differential
    dna_selected_batches = batch_selection("dna", ["Female", "Male"])
    ex_selected_batches = batch_selection("ex", ["Female", "Male"])

    # ---------------------------------------------
    # Reactive calculation for RNA choices
    # ---------------------------------------------
    @reactive.Calc
    def rna_choices_calc():
        selected_batches = rr_selected_batches()

        if not selected_batches:
            return ["Choose a batch, dilution, and sample to select RNAs!"]

        rna_set = set()
        for batch in selected_batches:
            batch_file = rna_rna_lists.get(batch)
            if batch_file and os.path.exists(batch_file):
                with open(batch_file, "r") as f:
                    rnas = [line.strip() for line in f if line.strip()]
                    rna_set.update(rnas)
        return sorted(rna_set)

    # ---------------------------------------------
    # Render the RNA selectize input dynamically
    # ---------------------------------------------
    @output
    @render.ui
    def rna_select_ui():
        choices = rna_choices_calc()
        return ui.input_selectize(
            "rna_select",
            "Select RNAs:",
            choices=choices,  # list of strings
            multiple=True,
            options=KEEP_SEARCH_OPTIONS,
        )

    from all_RNA_RNA_outputs import main as rna_main, batch_sex  # import your integrated script
    import os
    import asyncio
    from pathlib import Path

    # -------------------------
    # Shared helpers for background analyses (RNA–RNA, RNA–DNA, exploration)
    # -------------------------
    def start_progress(holder, message):
        """Open a progress bar and return a thread-safe progress(fraction, message) callback."""
        bar = ui.Progress(min=0, max=1)
        bar.set(0, message=message)
        holder["bar"] = bar
        loop = asyncio.get_running_loop()

        def progress(fraction, message):
            # Called from the worker thread; hand the update to the event loop
            loop.call_soon_threadsafe(lambda: bar.set(fraction, message=message))

        return progress

    def close_progress(holder):
        if holder["bar"] is not None:
            holder["bar"].close()
            holder["bar"] = None

    def show_task_error(analysis, error):
        """ValueErrors carry user-facing messages; anything else gets a generic one."""
        print(f"{analysis} analysis error: {error!r}")
        message = (str(error) if isinstance(error, ValueError)
                   else f"The {analysis} analysis could not be completed for this selection.")
        ui.notification_show(message, type="error", duration=10)

    # Progress bar for the run in flight; closed when the task finishes
    rna_rna_progress = {"bar": None}

    # -------------------------
    # Run analysis in a background thread so other sessions stay responsive
    # -------------------------
    @reactive.extended_task
    async def rna_rna_task(selected_rnas, selected_batches, progress):
        return await asyncio.to_thread(
            rna_main, selected_rnas, selected_batches,
            progress=progress,
        )

    # -------------------------
    # Start analysis only on button click
    # -------------------------
    @reactive.effect
    @reactive.event(input.run_rna_rna)
    def run_rna_rna_analysis():
        selected_batches = rr_selected_batches()
        selected_rnas = list(input.rna_select())

        # safety checks
        if not selected_batches or not selected_rnas:
            print("⚠️ Invalid input: must choose a batch, dilution, sample, and at least one RNA.")
            return
        if rna_rna_task.status() == "running":
            ui.notification_show("An RNA–RNA analysis is already running.", duration=5)
            return

        print(f"▶ Running RNA–RNA analysis for batches: {selected_batches}")

        progress = start_progress(rna_rna_progress, "Starting RNA–RNA analysis")
        rna_rna_task(selected_rnas, selected_batches, progress)

    # -------------------------
    # When a run finishes: close the progress bar, surface warnings/errors
    # -------------------------
    @reactive.effect
    def rna_rna_finished():
        status = rna_rna_task.status()
        if status == "running":
            return
        close_progress(rna_rna_progress)

        if status == "success":
            if rna_rna_task.value.get().get("loess_fitted") is False:
                ui.notification_show(
                    "Too few RNA pairs are shared between the male and female samples to fit LOESS "
                    "normalization, so the differential matrix shows median-centered log2 "
                    "fold change.",
                    type="warning",
                    duration=None,
                    id="loess_fallback",
                )
            else:
                ui.notification_remove("loess_fallback")
        elif status == "error":
            show_task_error("RNA–RNA", rna_rna_task.error.get())

    @output
    @render.ui
    def heatmap_panels():
        if rna_rna_task.status() == "error":
            return ui.p("")
        # Blank until the first run; shown as recalculating while a run is in flight
        result = rna_rna_task.result()

        # Detect number of batches based on what result contains
        has_batch2 = "batch2_img" in result and result["batch2_img"]

        # Always render the first heatmap (the male one in a differential)
        panels = [
            ui.panel_well(
                ui.h4(f"{batch_sex(result['batch1'])} Heatmap"),
                ui.div(
                    ui.tags.img(
                        src=f"data:image/png;base64,{result.get('batch1_img', '')}",
                        # Full size on wide screens, shrinks to fit the panel on narrow ones
                        style="width:600px; max-width:100%; height:auto; border:1px solid #ccc; border-radius:8px;"
                    ),
                    style="display:flex; justify-content:center; align-items:center; margin-top:10px;"
                )
            )
        ]

        # Add the second heatmap if present
        if has_batch2:
            panels.append(
                ui.panel_well(
                    ui.h4(f"{batch_sex(result['batch2'])} Heatmap"),
                    ui.div(
                        ui.tags.img(
                            src=f"data:image/png;base64,{result.get('batch2_img', '')}",
                            style="width:600px; max-width:100%; height:auto; border:1px solid #ccc; border-radius:8px;"
                        ),
                        style="display:flex; justify-content:center; align-items:center; margin-top:10px;"
                    )
                )
            )

        # Build the column layout dynamically
        content = [ui.layout_columns(*panels)]

        # Add subtraction matrix only if batch2 exists
        if has_batch2 and "subtraction_img" in result and result["subtraction_img"]:
            content.append(ui.br())
            content.append(
                ui.div(
                    ui.panel_well(
                        ui.h4("Subtraction Matrix"),
                        ui.div(
                            ui.tags.img(
                                src=f"data:image/png;base64,{result['subtraction_img']}",
                                style="width:1000px; max-width:100%; height:auto; border:1px solid #ccc; border-radius:8px;"
                            ),
                            style="display:flex; justify-content:center; align-items:center; margin-top:10px;"
                        )
                    ),
                    style="text-align:center;"
                )
            )

        return ui.div(*content)
    
    # --- Reactive calculation for RNA choices in the selected sample ---
    @reactive.Calc
    def rna_choices_calc_dna():
        selected_batches = dna_selected_batches()

        if not selected_batches:
            return ["Choose a batch, dilution, and sample to select RNAs!"]

        rna_set = set()
        for batch in selected_batches:
            batch_file = batch_to_file_dna.get(batch)
            if batch_file and os.path.exists(batch_file):
                with open(batch_file, "r") as f:
                    rnas = [line.strip() for line in f if line.strip()]
                    rna_set.update(rnas)
        return sorted(rna_set)

    # --- Render RNA selectize input dynamically ---
    @output
    @render.ui
    def rna_select_dna_ui():
        choices = rna_choices_calc_dna()
        return ui.input_selectize(
            "rna_select_dna",
            "Select RNAs:",
            choices=choices,
            multiple=True,
            options=KEEP_SEARCH_OPTIONS,
        )
    
    from all_RNA_DNA_outputs import run_rna_dna_pipeline

    rna_dna_progress = {"bar": None}

    # --- run pipeline in a background thread ---
    @reactive.extended_task
    async def rna_dna_task(batch, selected_rnas, progress):
        return await asyncio.to_thread(run_rna_dna_pipeline, batch, selected_rnas, progress=progress)

    # --- start pipeline on button click ---
    @reactive.effect
    @reactive.event(input.run_rna_dna)
    def run_rna_dna_analysis():
        selected_batches = dna_selected_batches()
        selected_rnas = list(input.rna_select_dna())

        if len(selected_batches) != 1:
            ui.notification_show("Choose a batch, dilution, and sample.", type="warning", duration=6)
            return
        if len(selected_rnas) < 2:
            ui.notification_show(
                "Select at least 2 RNAs. BindCompare compares where RNAs contact the DNA, "
                "pair by pair.",
                type="warning", duration=6,
            )
            return
        if rna_dna_task.status() == "running":
            ui.notification_show("An RNA–DNA analysis is already running.", duration=5)
            return

        progress = start_progress(rna_dna_progress, "Starting RNA–DNA analysis")
        rna_dna_task(selected_batches[0], selected_rnas, progress)

    # --- when a run finishes: close progress, surface skipped RNAs and errors ---
    @reactive.effect
    def rna_dna_finished():
        status = rna_dna_task.status()
        if status == "running":
            return
        close_progress(rna_dna_progress)

        if status == "success":
            skipped = rna_dna_task.value.get().get("skipped") or []
            if skipped:
                ui.notification_show(
                    "No RNA–DNA contacts in this sample for: " + ", ".join(skipped)
                    + ". They were left out of the comparison.",
                    type="warning", duration=None, id="rna_dna_skipped",
                )
            else:
                ui.notification_remove("rna_dna_skipped")
        elif status == "error":
            show_task_error("RNA–DNA", rna_dna_task.error.get())

    # --- render output ---
    @output
    @render.ui
    def bindcompare_output():
        status = rna_dna_task.status()
        if status == "error":
            return ui.p("")
        # Shown as recalculating while a run is in flight
        result = rna_dna_task.result()

        if "heatmap_b64" not in result or not result["heatmap_b64"]:
            return ui.p("No heatmap generated.")

        # Build the main heatmap panel
        content = [
            ui.panel_well(
                ui.h4("BindCompare Output"),
                ui.div(
                    ui.tags.img(
                        src=f"data:image/png;base64,{result['heatmap_b64']}",
                        style="width:800px; border:1px solid #ccc; border-radius:8px;"
                    ),
                    style="text-align:center; margin-bottom:20px;"
                )
            )
        ]

        # Add centered CSV download button if CSV is present
        if "csv_df" in result:
            content.append(
                ui.div(
                    ui.download_button(
                        "download_csv",
                        "Download CSV",
                        class_="btn-primary"
                    ),
                    style="text-align:center; margin-top:15px;"
                )
            )

        return ui.div(*content)

    @output
    @render.download(filename=f"fly_sprite-{date.today().isoformat()}-{random.randint(100, 999)}.csv")
    def download_csv():
        if rna_dna_task.status() != "success":
            return None
        result = rna_dna_task.value.get()
        if result and "csv_df" in result and result["csv_df"] is not None:
            df = result["csv_df"]  # this is your DataFrame
            buffer = io.StringIO()
            df.to_csv(buffer)  # keep the index: it holds the RNA row labels
            buffer.seek(0)  # rewind to the start
            return buffer
        return None
    
    # =====================================================
    # RNA Exploration Tool
    # =====================================================

    from rna_explorer import run_rna_interaction

    @reactive.Calc
    def rna_choices_calc_explore():
        selected_batches = ex_selected_batches()

        if not selected_batches:
            return ["Choose a batch, dilution, and sample first!"]

        rna_set = set()

        for batch in selected_batches:
            batch_file = explore_lists.get(batch)
            if batch_file and os.path.exists(batch_file):
                with open(batch_file, "r") as f:
                    rnas = [line.strip() for line in f if line.strip()]
                    rna_set.update(rnas)

        return sorted(rna_set)


    @output
    @render.ui
    def rna_select_explore_ui():
        # Leading "" keeps selectize from preselecting the first RNA
        return ui.input_selectize(
            "rna_select_explore",
            "Select ONE RNA:",
            choices=[""] + rna_choices_calc_explore(),
            selected="",
            multiple=False,
            options={"placeholder": "Type or pick an RNA"},
        )


    rna_explore_progress = {"bar": None}

    @reactive.extended_task
    async def rna_explore_task(batch, selected_rna, progress):
        return await asyncio.to_thread(run_rna_interaction, batch, selected_rna, progress=progress)

    @reactive.effect
    @reactive.event(input.run_rna_explore)
    def run_rna_explore_analysis():
        selected_batches = ex_selected_batches()
        selected_rna = input.rna_select_explore()

        if len(selected_batches) != 1:
            ui.notification_show("Choose a batch, dilution, and sample.", type="warning", duration=6)
            return
        if not selected_rna or selected_rna == "Choose a batch, dilution, and sample first!":
            ui.notification_show("Select an RNA to explore.", type="warning", duration=6)
            return
        if rna_explore_task.status() == "running":
            ui.notification_show("An RNA exploration is already running.", duration=5)
            return

        batch = selected_batches[0]
        print("Selected RNA:", selected_rna)
        print("Batch:", batch)
        progress = start_progress(rna_explore_progress, "Starting RNA exploration")
        rna_explore_task(batch, selected_rna, progress)

    @reactive.effect
    def rna_explore_finished():
        status = rna_explore_task.status()
        if status == "running":
            return
        close_progress(rna_explore_progress)
        if status == "error":
            show_task_error("RNA exploration", rna_explore_task.error.get())


    @output
    @render.ui
    def rna_explore_output():
        status = rna_explore_task.status()
        if status == "error":
            return ui.p("")
        # Shown as recalculating while a run is in flight
        result = rna_explore_task.result()

        if "table" not in result or not result["table"]:
            return ui.p(
                f"No clusters in this batch contain {result['summary']['rna']} "
                "together with another non-rRNA RNA."
            )

        df = pd.DataFrame(result["table"])

        header = ui.tags.tr(*[ui.tags.th(col) for col in df.columns])

        rows = [
            ui.tags.tr(*[ui.tags.td(str(val)) for val in row])
            for row in df.values
        ]

        return ui.panel_well(
            ui.h4("Results"),
            ui.p(
                f"Top {len(result['table'])} RNAs found in the same clusters as "
                f"{result['summary']['rna']}. Counts are clusters. rRNA partners are excluded.",
                class_="text-muted", style="text-align:center;",
            ),
            ui.div(
                ui.tags.table(
                ui.tags.thead(header),
                ui.tags.tbody(*rows),
                style="""
                    width: auto;
                    margin: 0 auto;
                        border-collapse: collapse;
                """
            ),
            style="display: flex; justify-content: center;"
    )
        )
    
    @reactive.Effect
    def _():
        tab = input.go_to_tab()
        if tab:
            ui.update_navs("tab", selected=tab)


# Images are served as static files (cached by the browser) rather than embedded in the page
app = App(app_ui, server, static_assets={"/img": Path(__file__).parent / "img"})

if __name__ == "__main__":
    import shiny

    shiny.run_app(
        "app:app",
        port=8000,
        reload=True,
        reload_includes=["app.py", "styles.css"],
        app_dir=str(Path(__file__).parent),
        launch_browser=True,
    )