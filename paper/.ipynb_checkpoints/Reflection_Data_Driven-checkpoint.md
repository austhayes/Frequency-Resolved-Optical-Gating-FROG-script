Which data-driven component from this unit (summary statistics, classical machine learning, or AutoML) could contribute to your project, and what question would it answer that your analytical or physical components cannot? If none is appropriate, explain why.

In the data driven component of this unit, I felt summary statistics was the most applicable to my project. My project deals with a ton of data (roughly 2048 x 133 data entries), so utilizing summary statistics would provide users with a good baseline of how there values lineup, ie. see how realistic they are to do a quick eye test of the data before any major mathematical operations have began. Especially with the wavelengths/frequencies, personally I would very much appreciate seeing the median, min, and max wavelengths/frequencies in the beginning notebook of my project just to have a quick reminder to investigate the data a bit before carrying on. Overall, I am working with a lot of data, so data driven practices in general are the best bet, having the rule of 10 is fantastic as I beat that by nearly 200 times, so there's a ton of data to use and go through throughout the project.


Do you have enough data to trust it? Describe your observations and features, how you would split the data to avoid leakage, and what baseline a model would have to beat.

Yes, I have nearly 2*10**5 data entries, with 133 columns. I would split the data up by the time delay time, the delay time is essentially the overlap between the two pulses, so each time delay corresponds to a differing waveform, grouping the data by the time delay would really showcase the effect of the different delay times. The baseline the model would need to beat would essentially be getting within an error (RMS) of roughly 5% of the real data. The goal would be to use a model to create a projection algorithm and obtain the nonlinear optical values needed to recreate the electric field vs. time (real time) of the light pulses. Overall, the realistic approach is just seeing how well it can mimic the grouped data cell by cell and then expanding this to the whole dataset as the error improved. At this point, I am currently just looking to see how well my projection algorithm can recreate the data, and from here I am working to find nonlinear optical values such as the group delay dispersion (GDD).


What evidence would you need before trusting its output, and what would a teammate need to repeat it? Which of Safe, Portable, Reproducible, Robust, or Literate would be hardest to achieve, and what concrete step would you take?

It would take a lot of trial and error with different sets of data with a consistenly low error when finding the RMS error of the projected and real data, ideally the error difference would be less than 1% (perfect world) but I would settle for an error between 1-2% consistenly (depending on the amount of data other users are inputting). To repeat this, a teammate would just need a lot of spectrometer data that was within a FROG setup, the main issue is just the amount of data and testing needed (time wise) but overall it wouldn't be the most difficult to test. Reproducibility I feel like would be the toughest. Running my projeciton algorithm right now, the results vary every time a cell gets ran which I have been working on but it's tough to get super similar data values given that it has to predict nearly 2*10**5 values and the error is taken over the whole dataset, so the main problem is that specific values may be off a bit (outliers) yet the main trend of the projected data isn't far off from the real data, so there's more volatility within the projected data. Overall, I haven't quite figured out how I should try to combat this, I am moreso concerned that higher error threshold sometimes yield better overall results than that with lower error thresholds within the projection algorithm. I have been sticking to about 5% RMS error thresholds within the projection algorithm and the error seems to be good so for now I will stay with this threshold and I plan to adjust the structure of some of the code by moving it into the if statement that sets some of the variables based off of the threshold RMS. 

FROM Assignment_Instructions_Part_4:

1. What varied across your array tasks, and what remained fixed? Why is that distinction important?

split_seed, max_time_mins, search_space, metric, CV folds, n jobs, n training observations, n features, as well as the sickit learn version and tpot versions all remained the same. The things that changed were the search_seed, candidate_count, pipeline_path, and pipeline_repr are the things that changed.
   
2. Was the selected pipeline clearly better than the other runs, or could its lead plausibly be search noise?

Every cv score was around 97% with the best being about 97.7% and the minimum being about 97.0% so I would say this is slightly high in the grand scheme of things as it's a nearly 1% variation across the minimum and maximum so I would say it's a large enough difference to where I would rather use the better scoring pipeline. 


3. How would the conclusion change if you ranked runs by their final test score instead of their training-only CV score?

Final test scores I would expect to differ a bit from the training scores as the training scores should ideally be utilizied to evaluate which method is best, then the tests should be executed with the best methodology, so I would expect the test scores to be nearer to the max, if not better than the best training data CV score. 

   
4. What resource settings, software versions, input data details, and output artifacts would a future teammate need to reproduce this experiment?

They'd need to make sure they're within the same environment, using miniforge3, and utilizing these same inputs/targets within the training data to accomplish the same task/reproduce the experiment: dataset.data, dataset.target, test_size=0.20, stratify=dataset.target, and random_state=args.split_seed. (Atleast per case)

   
5. Which of Safe, Portable, Reproducible, Robust, and Literate was hardest to achieve in this workflow? Identify one concrete improvement you would make before reusing it for research.

In this workflow, I feel like the literate or literacy portion was the toughest mostly due to assignment 4. I felt like it was tough to see what each portion of code in assignment 4 was doing (in its entirety) due to the amount of variables I was seeing that I hadn't seen before. The only concrete improvement I would make before using it for research would be to write a lot more comments about what each variable was within the code to provide users a quicker understanding of what the code is doing, in it's entirety. 
