      MODULE PARSSMI

      IMPLICIT NONE

!*    PARSSMI - SSMI PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94


!     NAME                    MEANING
!     ----                    -------
!     JPMXSMLI    MAX NUMBER OF SSM/I LINES IN 1 ORBIT
!     JPMXSMEL    MAX NUMBER OF ELEMENTS IN 1 SCANT

      INTEGER JPMXSMLI 
      INTEGER JPMXSMEL 
      PARAMETER (JPMXSMLI=4000) 
      PARAMETER (JPMXSMEL=64) 

!-----------------------------------------------------------------------

      END MODULE PARSSMI
