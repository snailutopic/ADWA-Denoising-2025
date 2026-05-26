1. Overall package structure
All code and data are contained in a zip file, and the classification file can be seen after decompression.

2. Noisy signal data and raw signal data
File name format: nois_signal_XXX.mat, originaln_Signal.mat
XXX represents the type of noise (such as Gaussian, impulse, etc.), which stores the original test signal with specific noise added (to ensure that the same experimental results can be reproduced)

3. Implementation of filtering algorithm
ADWA framework: uses independent naming, does not use the otherfilters prefix, and is reflected separately in the code, such as LVG, LVGM_LVM '(4-ADWA/LVGM and 3-ADWA/LVM' are both included in one file).
Other comparative algorithms: The file name format is otherfilters_new_for-xx.m, where xx also represents the noise type and includes various implementations of traditional or comparative filtering methods
(You can modify the noise type inside to complete the comparison of other noises. Changing the noise type is simply done by replacing it with. mat in the code.)

4. Filter result output
The file with the suffix xlsx stores the filtering results of various methods on noise signals

5. Monte Carlo simulation framework
File name format: monte-carlo_framework_for_AA
AA corresponds to the type of method used for multiple repeated experiments to evaluate the statistical performance of the algorithm in different noisy environments.

6 Explanation of Oil Acid Value Volt Ampere Curve Data for Steam Turbine
Because the confidentiality agreement can only provide partial test data for verifying the authenticity and applicability of our original manuscript. Delete it in the revised manuscript (specific reasons have been explained in detail in each reply letter)