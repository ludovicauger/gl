SUBROUTINE ACADVEC (KIDIA, KFDIA, KLON, KLEV, PDELP, PAPHI, PVAR, PVARW, PFVAR)

! ========================================================

!   Compute vertical flux of a variable with vertical speed PVARW

! ========================================================

!   Auteur: Yves Bouteloup, CNRM/GMAP

!   Date: 2010-12   

!     Modifications.
!     --------------

! ========================================================

! ---------------
! INPUT VARIABLES
! ---------------

! KIDIA, : START OF HORIZONTAL LOOP 
! KFDIA  : END OF HORIZONTAL LOOP     
! KLON   : HORIZONTAL DIMENSION
! KLEV  : VERTICAL DIMENSION
! PDELP  : LAYER THICKNESS IN PRESSURE UNITS.
! PAPHI  : GEOPOTENTIAL ON HALF-LEVELS.
! PVAR   : INPUT VARIABLE ON FULL LEVEL
! PVARW  : VERTICAL SPEED OF VARIABLE PVAR ON FULL LEVEL (positive from top to bottom)


! ---------------
! OUTPUT VARIABLE
! ---------------

! PFVAR  : FLUX OF VARIABLE PVAR ON HALF LEVEL (Positive from top to bottom)

! ========================================================

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY2   , ONLY : TSPHY
USE YOMCST    , ONLY : RG

! --------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)     :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)     :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)     :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)     :: KLEV 
REAL(KIND=JPRB)   ,INTENT(IN)     :: PVAR (KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)     :: PVARW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)     :: PDELP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)     :: PAPHI(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)    :: PFVAR(KLON,0:KLEV) 

! --------------------------------------------------------

REAL(KIND=JPRB) :: ZP1(KLON,KLEV), ZP2(KLON,KLEV), ZDZV(KLON,KLEV), ZDZL(KLON,KLEV), ZEPS

REAL(KIND=JPRB) :: ZFUP(KLON,0:KLEV), ZFDN(KLON,0:KLEV), ZALTIH(KLON,0:KLEV)       
REAL(KIND=JPRB) :: ZDPSG(KLON,KLEV)

INTEGER(KIND=JPIM) :: JLEV, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! --------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACADVEC',0,ZHOOK_HANDLE)
! --------------------------------------------------------

ZFDN(:,:) = 0.0_JPRB
ZFUP(:,:) = 0.0_JPRB

!- - - - - - - - - - - - - - -
IF (TSPHY > 0.0_JPRB) THEN
!- - - - - - - - - - - - - - -

! Some intialisation
  DO JLEV = 1, KLEV
    DO JLON = KIDIA, KFDIA
      ZDPSG(JLON,JLEV) = PDELP(JLON,JLEV) / RG
    ENDDO        
  ENDDO  
  DO JLEV = 0, KLEV
    DO JLON = KIDIA, KFDIA
      ZALTIH(JLON,JLEV) = PAPHI(JLON,JLEV) / RG 
    ENDDO
  ENDDO
  ZEPS = 1.E-20_JPRB


! First loop : From top to bottom

  DO JLEV = 1, KLEV
    DO JLON = KIDIA, KFDIA
      ZDZV(JLON,JLEV) = MAX(0._JPRB,-PVARW(JLON,JLEV))*TSPHY
      ZDZL(JLON,JLEV) = ZALTIH(JLON,JLEV-1) - ZALTIH(JLON,JLEV)
      ZP1(JLON,JLEV)  = MIN(1._JPRB , ZDZV(JLON,JLEV)/ZDZL(JLON,JLEV))
      ZP2(JLON,JLEV)  = MAX(0._JPRB,1._JPRB - ZDZL(JLON,JLEV)/MAX(ZEPS,ZDZV(JLON,JLEV)))
      ZFDN(JLON,JLEV) = ZP1(JLON,JLEV)*ZDPSG(JLON,JLEV)*PVAR(JLON,JLEV)/TSPHY + ZP2(JLON,JLEV)*ZFDN(JLON,JLEV-1)
    ENDDO
  ENDDO    

! Second loop : From bottom to top

  DO JLEV = KLEV, 1, -1
    DO JLON = KIDIA, KFDIA
      ZDZV(JLON,JLEV) = MAX(0._JPRB,PVARW(JLON,JLEV))*TSPHY
      ZDZL(JLON,JLEV) = ZALTIH(JLON,JLEV-1) - ZALTIH(JLON,JLEV)
      ZP1(JLON,JLEV)  = MIN(1._JPRB , ZDZV(JLON,JLEV)/ZDZL(JLON,JLEV))
      ZP2(JLON,JLEV)  = MAX(0._JPRB,1._JPRB - ZDZL(JLON,JLEV)/MAX(ZEPS,ZDZV(JLON,JLEV)))
      ZFUP(JLON,JLEV-1) = ZP1(JLON,JLEV)*ZDPSG(JLON,JLEV)*PVAR(JLON,JLEV)/TSPHY + ZP2(JLON,JLEV)*ZFUP(JLON,JLEV)
    ENDDO
  ENDDO    


!- - - - - - - - - - - - - - - - - - - - - - -
ENDIF  ! End of test on TSPHY > 0.0_JPRB
!- - - - - - - - - - - - - - - - - - - - - - -

!  Final loop construction of net flux

DO JLEV = 0, KLEV
  DO JLON = KIDIA, KFDIA
    PFVAR(JLON,JLEV) = ZFDN(JLON,JLEV) - ZFUP(JLON,JLEV) 
  ENDDO
ENDDO   

! --------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACADVEC',1,ZHOOK_HANDLE)
END SUBROUTINE ACADVEC
