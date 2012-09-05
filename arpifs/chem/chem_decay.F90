 SUBROUTINE CHEM_DECAY &
 &    (KIDIA  , KFDIA , KLON, KLEV, PTSTEP, PRSF1, PGELAT, &
 &      PCEN ,PTENC) 

!**   DESCRIPTION 
!     ----------
!
!   DECAY routine for IFS chemistry 
!
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_DECAY* IS CALLED FROM *CHEM_MASTER*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! PTSTEP:  Time step in seconds 
! PCEN(KLON,KLEV,NCHEM)        : CONCENTRATION OF TRACERS           (kg/kg)
! PRSF1(KLON,KLEV)            : FULL-LEVEL PRESSURE           (Pa)
! PGELAT(KLON)                : LATITUDE (RADIANS)

! OUTPUTS:
! -------
! PTENC  (KLON,KLEV,NCHEM)     : TENDENCY OF CONCENTRATION OF TRACERS BCEUASE OF DEACY(kg/kg s-1)
!
! LOCAL:
! -------
!
! ZCEN(KLON,KLEV,NCHEMNCHEM)        : CONCENTRATION OF TRACERS           (kg/kg)
! ZTENC(KLON,KLEV,NCHEM)       : TOTAL TENDENCY OF CONCENTRATION OF TRACERS BEFORE(kg/kg s-1)

!
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-07-22




USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
! NCHEM : number of chemical species
! YCHEM : Data structure with Chemistry meta data 
USE YOM_YGFL , ONLY : NCHEM , YCHEM 


IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB),INTENT(INOUT)   :: PTENC(KLON,KLEV, NCHEM)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV, NCHEM) 
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV) 
REAL(KIND=JPRB),INTENT(IN)    :: PGELAT(KLON) 


!
!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JK, JL, JT, IO3ST
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZTDECAY, Z200, ZPTROPO 


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CHEM_DECAY',0,ZHOOK_HANDLE)
IO3ST = -1

!*       1.     CALCULATE TENDECIES  
!              -------------------

! Loop over Chemical species 
DO JT=1,NCHEM 
  IF ( TRIM(YCHEM(JT)%CNAME) == 'O3ST' ) IO3ST = JT 
  IF ( YCHEM(JT)%REFOLD > 0.0_JPRB) THEN 
! loss is ZTDECAY * Concentration 
   ZTDECAY=(EXP(-1.0_JPRB*PTSTEP/(YCHEM(JT)%REFOLD*86400.0_JPRB))-1.0_JPRB)/PTSTEP
! loop over levels
    DO JK=1,KLEV
! loop over points  
      DO JL=KIDIA,KFDIA
! calculate tendency  
        PTENC(JL,JK,JT)  =  PTENC(JL,JK,JT) + PCEN(JL,JK,JT)*ZTDECAY  
      ENDDO
    ENDDO
  ENDIF
ENDDO

!
!  tropospheric stratopshere tracer POLMIP 
IF (IO3ST > 0 ) THEN
 Z200 = 200.0_JPRB * 1.0E-9 *(  48.0 / 29.0)  
 DO JK=1,KLEV
   DO JL=KIDIA,KFDIA
     ZPTROPO=23000_JPRB - 14800_JPRB * (COS(PGELAT(JL)))**4_JPIM
     IF (PRSF1(JL,JK) <= ZPTROPO)  THEN
         ! set stratoshere to 200 ppbv
         PTENC(JL,JK,IO3ST) = ( Z200 - PCEN(JL,JK, IO3ST ) ) /PTSTEP 
     ENDIF
   ENDDO
 ENDDO
ENDIF


IF (LHOOK) CALL DR_HOOK('CHEM_DECAY',1,ZHOOK_HANDLE )
END SUBROUTINE CHEM_DECAY 

