C
C!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
C
C                   ECMWF local GRIB use definition 5.
C                         Forecast probability data.
C                   ----------------------------------
C
C
C                    Words 38-41 as for definition 1.  
C                    Word 39 = 16 to indicate forecast probabilities.
C
C                    42  Forecast probability number
C
C                    43  Total number of forecast probabilities
C
C                    44  Threshold units decimal scale factor:
C                                 +/- power of 10 (or zero)
C                                 top bit = 1 for negative values
C
C                    45  Threshold indicator:
C                                 1 = only lower threshold present
C                                 2 = only upper threshold present
C                                 3 = both upper and lower thresholds
C                                     present
C
C                    46  Lower threshold value
C
C                    47  Upper threshold value
C
C
C!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
C       
