% start and end (s) of the 32 excerpts on the timeline of the two runs
data = readmatrix('../../data/stimuli/start_end.csv');
data_global = data;
data_global(1:16, :)  = data(1:16, :)  - data(1, 1);  % remove the initial delay of run 1
data_global(17:32, :) = data(17:32, :) - data(17, 1) + 2515;  % run 2 starts after the 2515 volumes of run 1
save('../../data/stimuli/data_global', 'data_global');
