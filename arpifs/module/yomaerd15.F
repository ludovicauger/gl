      MODULE YOMAERD15

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*     *YOMAERD15* SPECTRAL DISTRIBUTION OF AEROSOLS
!*                       FROZEN VERSION (CYCLE 15) OF YOEAERD
!     ------------------------------------------------------------------

      REAL,ALLOCATABLE:: CVDAES15(:) 
      REAL,ALLOCATABLE:: CVDAEL15(:) 
      REAL,ALLOCATABLE:: CVDAEU15(:) 
      REAL,ALLOCATABLE:: CVDAED15(:) 


      REAL RCAEOPS15 
      REAL RCAEOPL15 
      REAL RCAEOPU15 
      REAL RCAEOPD15 
      REAL RCTRBGA15 
      REAL RCVOBGA15 
      REAL RCSTBGA15 
      REAL RCTRPT15 
      REAL RCAEADM15 
      REAL RCAEROS15 

      REAL RAESC15(66) 
      REAL RAESS15(55) 
      REAL RAELC15(66) 
      REAL RAELS15(55) 
      REAL RAEUC15(66) 
      REAL RAEUS15(55) 
      REAL RAEDC15(66) 
      REAL RAEDS15(55) 
      REAL RCAEADK15(3) 


!*     *YOMAERD15* SPECTRAL DISTRIBUTION OF AEROSOLS.
!                     (TRIANGULAR *T10* TRUNCATION FOR AEROSOLS).

!        96-11: Ph. Dandin. Meteo-France
!     J.-J. MORCRETTE    E.C.M.W.F.     92/09/24  Adaptation to IFS
!     R.G AND M.J        E.C.M.W.F.     29/11/82.

!      NAME     TYPE      PURPOSE
!      ----     ----      -------

!     *CAES_*   REAL      *REFERS TO *SEA AEROSOLS.
!     *CAEL_*   REAL      *REFERS TO *LAND AEROSOLS.
!     *CAEU_*   REAL      *REFERS TO *URBAN AEROSOLS.
!     *CAED_*   REAL      *REFERS TO *DESERT AEROSOLS.
!     *C___C*   REAL      *REFERS TO *COS COMPONENT.
!     *C___S*   REAL      *REFERS TO *SIN COMPONENT.
!     *CAEOP_*  REAL      *CONSTANTS USED FOR AEROSOL COMPUTATIONS.
!     *C___S*   REAL      *REFERS TO *SEA AEROSOLS.
!     *C___L*   REAL      *REFERS TO *LAND AEROSOLS.
!     *C___U*   REAL      *REFERS TO *URBAN AEROSOLS.
!     *C___D*   REAL      *REFERS TO *DESERT AEROSOLS.
!     *C__BGA*  REAL      *CONSTANTS USED FOR AEROSOL COMPUTATIONS.
!     *CVDAE_*  REAL      *CONSTANTS USED FOR AEROSOL COMPUT. (NFLEV+1)
!     *RCTRPT15*   REAL      *CONSTANTS USED FOR AEROSOL COMPUTATIONS.
!     *RCAEADK15*  REAL      *CONSTANTS USED FOR AEROSOL COMPUTATIONS.
!     *RCAEADM15*  REAL      *CONSTANTS USED FOR AEROSOL COMPUTATIONS.
!     *RCAEROS15*  REAL      *BACKGROUND VALUE IN ABSENCE OF AEROSOLS.
!     ------------------------------------------------------------------
      END MODULE YOMAERD15
