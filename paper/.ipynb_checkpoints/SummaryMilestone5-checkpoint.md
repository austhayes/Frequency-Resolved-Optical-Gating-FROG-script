The main project workflow that was automated or standardized is the aspect of just using the frog.py python package as all of the math and important equations are within the package. Within the notebooks, I provide step by step instructions on how to execute the programs to go from an intensity vs. wavelength and delay time to the electric field waveform, to finding the group delay dispersion which are vital parts to this project. The waveform portion is honestly an add on that I have spent a lot of time working on. The idea is to get a general waveform from the middle of the dataset as each waveform at each of these different time steps looks different, but in my eyes adding in the waveform acquisition technique and validating that it appears as a regular waveform adds to the credibility of the project. The command or tool used to run the project is essentially notebook based, if a user starts in numerical order at the end of the project they'll be able to get all of the required data and results that they'd need, and more, from the FROG data they've obtained. Overall, the main commands needed are just to setup the environment (make init, see notebook 1), once the environment is setup, the users can simply follow the notebooks starting from "1_NewLoadFrogTrace.ipynb" the steps are all described within the notebook so all the user has to do is open that notebook and they will be on the correct track. The steps needed to setup the environment are outlined in "1_NewLoadFrogTrace.ipynb", but below you can see the same steps: We will begin by making sure users are within the environment: FROG_ENV. Access the environment by running the following code in the command line:

     A. make init
     
     
     B. conda activate FROG_ENV

 
     C. conda install ipykernel
     

     D. python -m ipykernel install --user --name=FROG_ENV --display-name "Python (FROG_ENV)"
     

     E. If you use jupyer lab write: jupyter lab, if you use jupyter notebook write: jupyter notebook

This will allow the user to setup and enter the environment, from here just follow the steps outlined in the notebook with your spectrometer data and you will be able to obtain all the data needed from your FROG trace. (The analysis is still in progress, working on figuring out how to get a good E field waveform, and getting the group delay dispersion.) The main things I need to work on before the end of this project are just polishing up the waveform (most likely just going to apply some smoothing function) and obtaining the group delay dispersion. Unit conversions need to be better outlined as well to make sure all data has the correct units at the end of the project.