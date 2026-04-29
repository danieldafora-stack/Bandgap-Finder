Band gap and Urbach energy estimation from Tauc-transformed reflectance data
============================================================================

This repository contains MATLAB scripts for estimating the optical band gap (Eg)
and Urbach energy from an experimental diffuse-reflectance dataset that has
already been transformed into a Tauc-type curve.

The code searches automatically for a suitable linear region in the Tauc plot,
fits a baseline, estimates the band gap from the intersection of those two
lines, calculates uncertainty using a joint linear model and bootstrap, and then
estimates the Urbach energy from the sub-band-gap exponential absorption tail.


Files included
--------------

1. Eg_est_simple.m
   Main script. Run this file to process one experimental CSV file.

   It performs the following steps:
   - Reads the experimental CSV file.
   - Uses column 1 as the energy axis, normally in eV.
   - Uses column 2 as the transformed reflectance/intensity signal.
   - Searches for a linear Tauc region using sliding windows.
   - Finds a flat baseline region using baseline.m.
   - Calculates Eg from the intersection of the Tauc line and baseline.
   - Estimates uncertainty using fitlm and bootstrap resampling.
   - Calls Urbach_energy_fitlm.m to calculate the Urbach energy.
   - Plots the fitted Tauc line, baseline, selected regions and Eg position.
   - Exports the results to a spreadsheet file beginning with the name "gap".

2. baseline.m
   Helper function used by Eg_est_simple.m.

   It searches for the flattest part of the curve inside a user-defined index
   range and fits a straight baseline to that region.

3. Urbach_energy_fitlm.m
   Helper function used by Eg_est_simple.m.

   It estimates the Urbach energy by fitting a straight line to ln(F(R)) versus
   energy below the calculated band gap.


Required software
-----------------

- MATLAB.
- Statistics and Machine Learning Toolbox, because the code uses fitlm.

The code was written as a MATLAB script workflow, not as a packaged app.


Where to put the experimental file
----------------------------------

Place the experimental CSV file in the same folder as these MATLAB files:

- Eg_est_simple.m
- baseline.m
- Urbach_energy_fitlm.m
- your_experimental_file.csv

For example:

project_folder/
    Eg_est_simple.m
    baseline.m
    Urbach_energy_fitlm.m
    Cl-EtOH.csv

The current script is hard-coded to read:

    Cl-EtOH.csv

To use a different experimental file, open Eg_est_simple.m and change this line:

    filename = ("Cl-EtOH.csv");

For example:

    filename = ("my_sample.csv");


Expected CSV format
-------------------

The CSV file should have one header row followed by numerical data.

The script currently reads the file using:

    f = csvread(filename,1,0);

This means MATLAB skips the first row and starts reading from row 2.

The expected columns are:

Column 1: Energy, normally in eV
Column 2: Tauc-transformed reflectance or signal, for example F(R)

Example:

Energy_eV,F_R
1.50,0.012
1.51,0.013
1.52,0.014
...

Important: the code assumes that the second column is already transformed into
the signal you want to fit. If your raw data are percentage reflectance, you may
need to uncomment or modify the Kubelka-Munk transformation section inside
Eg_est_simple.m.


How to run
----------

1. Open MATLAB.

2. Set the Current Folder to the folder containing the three .m files and the
   experimental CSV file.

3. Open Eg_est_simple.m.

4. Check that the filename line matches your experimental CSV file:

       filename = ("Cl-EtOH.csv");

5. Adjust the fitting parameters if necessary. The most important ones are:

       MinChunk = round(20);       minimum size of Tauc fitting window
       MaxChunk = round(50);       maximum size of Tauc fitting window
       winsize = 60;               baseline fitting window size
       iv = 800; fv = 1000;        index range where the baseline is searched
       Slomin = 0.7; Slomax = 3;   accepted slope range for Tauc linear region
       wsize = 10;                 Urbach fitting window size
       iU = 691;                   starting index for Urbach search

6. Run Eg_est_simple.m.

The script will print values such as:

- Eg from the joint linear fit.
- Analytic 1-sigma uncertainty.
- Bootstrap confidence interval.
- Urbach energy.
- Model diagnostics.

It will also generate plots showing the fitted regions.


Output file
-----------

The script writes a spreadsheet output using:

    writematrix(ExpMat, strcat('gap', ext), 'FileType', 'spreadsheet');

If the input file is:

    Cl-EtOH.csv

then the output file will be named approximately:

    gapCl-EtOH

Depending on your MATLAB version and system settings, MATLAB may save this as an
Excel-compatible spreadsheet. If you want a clearer filename, you can replace
the export line with something like:

    writematrix(ExpMat, "gap_Cl-EtOH.xlsx");


Meaning of the main output columns
----------------------------------

The exported matrix contains the raw data, selected fitting points, fitted lines
and summary values. The most important columns are:

Column 1: Energy
Column 2: Experimental signal, F(R) or equivalent
Column 3: Initial Tauc fitted line
Column 4: Energy points selected for the Tauc fit
Column 5: Signal points selected for the Tauc fit
Column 7: Estimated band gap, Eg
Column 9: Lower bootstrap confidence interval for Eg
Column 10: Upper bootstrap confidence interval for Eg
Column 11: Best Tauc-region R-squared value
Column 12: Baseline-to-Tauc slope ratio
Column 13: Condition number of the joint fitting matrix
Column 14: Urbach energy
Column 15: Lower confidence interval for Urbach energy
Column 16: Upper confidence interval for Urbach energy
Column 17: Urbach fit R-squared value
Column 18: Baseline fitted values
Column 19: Energy values used for Urbach analysis
Column 20: ln(F(R)) values used for Urbach analysis
Column 21: Urbach fitted x values
Column 22: Urbach fitted y values


Important notes before uploading to GitHub
------------------------------------------

1. Possible issue with polyfit R-squared

   In standard MATLAB, polyfit does not return S.rsquared. The structure S from
   polyfit normally contains fields such as R, df and normr, but not rsquared.
   Therefore this line in Eg_est_simple.m may cause an error:

       if S.rsquared > R2Max

   A safer option is to calculate R-squared manually or use fitlm for this part.

2. Possible issue with Slopevec dimensions

   Slopevec is created as:

       Slopevec = zeros(MaxChunk - MinChunk, TL - MinChunk);

   but later it is filled using:

       Slopevec(chunkR, chunkS) = p(1);

   Since chunkR can become much larger than MaxChunk - MinChunk, this may cause
   an indexing error. A safer allocation would be:

       Slopevec = zeros(TL - MinChunk, MaxChunk - MinChunk);

3. File name is hard-coded

   The script currently reads only the file specified by the filename variable.
   For GitHub users, consider adding an example dataset or instructions telling
   users exactly where to change the filename.

4. Baseline and Urbach indices are dataset-specific

   The values iv, fv and iU depend on the length and shape of your experimental
   data. Users may need to change these values for each sample.

5. Input signal must be positive for Urbach analysis

   Urbach_energy_fitlm.m applies log(F). Any zero or negative values are removed
   before fitting.


Suggested repository structure
------------------------------

A clean GitHub structure could be:

Bandgap-Urbach-MATLAB/
    README.txt
    Eg_est_simple.m
    baseline.m
    Urbach_energy_fitlm.m
    data/
        Cl-EtOH.csv
    results/

If you use the data/ folder, remember to update the filename in Eg_est_simple.m:

    filename = fullfile("data", "Cl-EtOH.csv");


Citation / acknowledgement
--------------------------

This code is intended for analysis of optical band gap and Urbach energy from
Tauc-transformed diffuse reflectance data. If used in a thesis, report or paper,
please describe the fitting parameters used for each dataset, especially the
chosen baseline region, Tauc slope limits and Urbach fitting window.
