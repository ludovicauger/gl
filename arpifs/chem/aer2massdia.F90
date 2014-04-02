 SUBROUTINE AER2MASSDIA  &
 &    (KIDIA  , KFDIA , KLON, KLEV , KVCLIS, KTRAC, KCHEM , KAERO,  &
 &     PTSTEP, KFLDX, KFLDX2 , KLEVX, &
 &     PEXTRA ,  PDELP, &
 &     PAERDDP, PAERSDM, PAERSRC)

!**   DESCRIPTION 
!     ----------
!
!   Ffill aer diagnostic in iextra fields for massdia chem  
!
!
!
!**   INTERFACE.
!     ----------
!          *AER2MASSDIA  IS CALLED FROM *CALLPAR*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! KTRAC :  Number tracers 
! KCHEM :  Array maps chemical species into tracer array  (NCHEM <= KTRAC)
! KAERO :  Array maps chemical aerosol into tracer array  
! PTSTEP:  Time step in seconds 
! PDELP(KLON,KLEV)            : Pressure layer depth   (Pa)
! PAERDDP(KLON,NACTAERO) : aerosol dry deposition 
! PAERSDM(KLON,NACTAERO)  : aerosol sedimentation 
! PAERSRC(KLON,NACTAERO)  : aerosol source term 

!
! INOUPUTS:
!--------
!
! PEXTRA(KLON,KLEVX,KFLDX)     : extra 3d field for diagnostics
!
! LOCAL:
! -------
!
! 
!     Externals.  
!     ---------                  
!      CHEM_INI_EXT              
!
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2013-11-05




USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : NAERO, NACTAERO, NCHEM 
USE CHEM_MIX, ONLY : IEXTR_EM, IEXTR_DD, IEXTR_WD, IEXTR_CH, IEXTR_NG, IEXTR_FE 


IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV, KVCLIS
INTEGER(KIND=JPIM),INTENT(IN) :: KTRAC, KLEVX, KFLDX, KFLDX2
INTEGER(KIND=JPIM),INTENT(IN) :: KCHEM(NCHEM) , KAERO(NAERO)


REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB),INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(INOUT) :: PEXTRA(KLON,KLEVX,KFLDX)
REAL(KIND=JPRB),INTENT(IN)    :: PAERDDP(KLON, NACTAERO)  
REAL(KIND=JPRB),INTENT(IN)    :: PAERSDM(KLON,NACTAERO)   
REAL(KIND=JPRB),INTENT(IN)    :: PAERSRC(KLON,NACTAERO)   



!
!*       0.5   LOCAL VARIABLES
!              ---------------
INTEGER(KIND=JPIM) :: JK, JL, JT, INO, IJOUT, IPOS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!#include "chem_inext.intfb.h"

IF (LHOOK) CALL DR_HOOK('AER2MASSDIA',0,ZHOOK_HANDLE)
! 
!   CALL CHEM_INEXT( KIDIA , KFDIA  , KLON , KLEV , NCHEM, KLEVX,  ZDELP, PTSTEP,ZTENC1, ZTENC0, ZEXTR)

   DO JT=1,NACTAERO 
     DO JL=KIDIA,KFDIA
!       aerosol emissions are added in chem_initflux   
       PEXTRA(JL,JT+NCHEM, IEXTR_EM) = PEXTRA(JL,JT + NCHEM, IEXTR_EM ) - PAERSRC(JL,JT) * PTSTEP   
       PEXTRA(JL,JT+NCHEM, IEXTR_DD) = PEXTRA(JL,JT + NCHEM, IEXTR_DD ) - PAERDDP(JL,JT) * PTSTEP   
       PEXTRA(JL,JT+NCHEM, IEXTR_DD) = PEXTRA(JL,JT + NCHEM, IEXTR_DD ) - PAERSDM(JL,JT) * PTSTEP   
     ENDDO
   ENDDO  


IF (LHOOK) CALL DR_HOOK(' AER2MASSDIA ',1,ZHOOK_HANDLE )
END SUBROUTINE AER2MASSDIA  


