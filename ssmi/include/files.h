C Common files.h
C     Filenames used by SSM/I 1dvar
C     FILCOVB: input contains covariance of background
C     FILCOVO: input contains covariance of obs/RT model
C     FILBIASO: input contains bias of obs/RT model
C     FILCMIX: input contains coef for mixed gas 
C     FILCMIX: input contains coef for water vapour
C
      CHARACTER*80    FILCOVB,FILCOVO,FILBIASO
      CHARACTER*80    FILCMIX,FILCWAT
      COMMON /FILNAM/ FILCOVB,FILCOVO,FILBIASO,FILCMIX,FILCWAT
C   
C   
