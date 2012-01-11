SUBROUTINE VDFHGHTHL (KSTEP, KIDIA , KFDIA  , KLON  , KLEV   , KDRAFT, PTMST,&
                   & PUM1, PVM1, PTM1    , PQM1  , PLM1   , PIM1  , PAM1,&
                   & PAPHM1  , PAPM1 , PGEOM1 , PGEOH , &
                   & PKHFL   , PKQFL , PKUFL  , PKVFL, &
! OUTPUT
                   & PMFLX  , &        
                   & PTHLUH  , PQTUH   , PTHTVUH, & 
                   & PQCUH, PQIUH, PUUH, PVUH, &
                   & KGFL_EZDIAG, PEZDIAG, &
                   & PTENDQVUP, PTENDTUP, PSURFPREP, PSURFSNOW)
                     
!     ------------------------------------------------------------------

!**   *ARO_VDFHGHT* - INTERFACE TO VDFHGHT to be called from 
!                                          the main physics interface of Arome APL_AROME


!     PURPOSE
!     -------

!     PREPARE VARIABLE AND CALL VDFHGHTN

!     INTERFACE
!     ---------

!     *VDFHGHTN* IS CALLED BY *VDFMAIN*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KSTEP*        TIME STEP
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KDRAFT*       NUMBER OF EXPLICITLY MODELED DRAFTS - CURRENTLY 3:
!                    1: test parcel
!                    2: rising dry thermals which stop at cloud base or inversion
!                    3: rising dry thermals which become cloudy
!                    (4: downdrafts .. to be done?)

!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)        S
!     *PTM1*         TEMPERATURE AT T-1                           K
!     *PUM1*         X_VELOCITY COMPONENT AT T-1                  M/S
!     *PVM1*         V-VELOCITY COMPONENT AT T-1                  M/S
!     *PQM1*         SPECIFIC HUMUDITY AT T-1                     KG/KG
!     *PLM1*         SPECIFIC CLOUD LIQUID WATER AT T-1           KG/KG
!     *PIM1*         SPECIFIC CLOUD ICE AT T-1                    KG/KG
!     *PAM1*         CLOUD FRACTION AT T-1                        KG/KG
!     *PAPHM1*       PRESSURE AT HALF LEVEL AT T-1                PA
!     *PAPM1*        PRESSURE AT FULL LEVEL AT T-1                PA
!     *PGEOM1*       GEOPOTENTIAL AT T-1                          M2/S2
!     *PGEOH*        GEOPOTENTIAL AT HALF LEVEL                   M2/S2
 
!     *PKHFL*        SURFACE KINEMATIC HEAT FLUX                  K*M/S
!     *PKQFL*        SURFACE KINEMATIC MOISTURE FLUX              M/S
!     *PKUFL*        SURFACE KINEMATIC ZONAL WIND FLUX     
!     *PKVFL*        SURFACE KINEMATIC MERIDIONAL WIND FLUX

!     OUTPUT PARAMETERS (REAL):
!     *PMFLX*        PBL MASS FLUX                                M/S
!     *PTHLUH*       UPDRAFT GENERALIZED LIQUID STATIC ENERGY (SLG)
!                    AT HALF LEVEL                                M2/S2
!     *PQTUH*        UPDRAFT SPECIFIC TOTAL WATER AT HALF LEVEL   KG/KG
!     *PTHTVUH*      UPDRAFT virt pot. temp. (for TKE scheme) AT HALF LEVEL K 
!     *PQCUH*        UPDRAFT SPECIFIC TOTAL WATER AT HALF LEVEL   KG/KG
!     *PQIUH*        UPDRAFT SPECIFIC TOTAL WATER AT HALF LEVEL   KG/KG
!     *PUUH*         UPDRAFT X-MOMENTUM
!     *PVUH*         UPDRAFT Y-MOMENTUM
!     *PTENDTUP*     TENDENCIES FOR NON-CONSERVED AROME
!     *PTENDQVUP*    VARIABLES DUE TO UPDRAFT PRECIPITATION (AND ITS EVAPORATION)
!     *PSURFPREP*   
!     *PSURFSNOW*                   

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     A.P. SIEBESMA and S. MALARDEL   May 2007   
!     Wim de Rooy                     August 2008
!                include tendencies due to updraft rain/snow, and export
!                surface precipitation/snow
!     2011-06: M. Jerczynski - some cleaning to meet norms

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RLVTT    ,&
                    & RLSTT    ,RATM

IMPLICIT NONE


!*         0.1    GLOBAL VARIABLES

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDRAFT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKHFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKQFL(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKUFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKVFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFLX(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTHLUH(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQTUH(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTHTVUH(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQCUH(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQIUH(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUUH(KLON,0:KLEV,KDRAFT) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVUH(KLON,0:KLEV,KDRAFT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGFL_EZDIAG
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEZDIAG(KLON,KLEV,KGFL_EZDIAG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDQVUP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSURFPREP(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSURFSNOW(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDTUP(KLON,KLEV) 

!*         0.2    LOCAL VARIABLES

REAL(KIND=JPRB)      :: ZPFPLVN(KLON,0:KLEV) 
REAL(KIND=JPRB)      :: ZPFPLVL(KLON,0:KLEV) 
REAL(KIND=JPRB)      :: ZKMFL(KLON)
REAL(KIND=JPRB), ALLOCATABLE :: ZEXTR2(:,:), ZEXTRA(:,:,:)
INTEGER(KIND=JPIM)   :: IFLDX2, ILEVX, IFLDX
REAL(KIND=JPRB)      :: ZSLGUH(KLON,0:KLEV,KDRAFT),ZFRACB(KLON,KDRAFT), &
  & ZZPTOP(KLON,KDRAFT),ZZPLCL(KLON,KDRAFT)
INTEGER(KIND=JPIM)   :: IPLCL(KLON,KDRAFT), IPTOP(KLON,KDRAFT), IPLZB(KLON,KDRAFT)
REAL(KIND=JPRB)      :: ZWUAVG(KLON), ZRICUI(KLON), ZMCU(KLON), ZBIR(KLON), &
  & ZWQT(KLON,0:KLEV), ZWQT2(KLON,0:KLEV)
LOGICAL              :: LLODNODECP(KLON), LLODRUNDRY(KLON) 
INTEGER(KIND=JPIM)   :: IPBLTYPE(KLON) 

REAL(KIND=JPRB)       :: ZRSCP,ZINVATM
REAL(KIND=JPRB)       :: ZINVDZRHO              !   -1/(dz*rho)

REAL(KIND=JPRB)       :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)    :: JLON,JLEV,JDRAFT

#include "vdfhghtnhl.intfb.h"

IF (LHOOK) CALL DR_HOOK('VDFHGHTHL',0,ZHOOK_HANDLE)

! Compute surface momentum flux
ZKMFL(:) = SQRT(PKUFL(:)**2 + PKVFL(:)**2)

! Non used input arguments
ZBIR = 0.
LLODNODECP = .FALSE.
LLODRUNDRY = .FALSE.


! ALLOCATE OUTPUT
IFLDX2=60
IFLDX=60
ILEVX=KLEV+1
ALLOCATE(ZEXTR2(KLON,IFLDX2))
ALLOCATE(ZEXTRA(KLON,ILEVX,IFLDX))

PMFLX=0._JPRB
ZSLGUH=0._JPRB
PQTUH=0._JPRB
PTHLUH=0._JPRB
ZPFPLVL=0._JPRB
ZPFPLVN=0._JPRB
PSURFPREP=0._JPRB
PSURFSNOW=0._JPRB
PTENDQVUP=0._JPRB
PTENDTUP=0._JPRB

CALL VDFHGHTNHL ( &
  & KIDIA , KFDIA, KLON, KLEV, KDRAFT, PTMST, KSTEP,&
  & PUM1, PVM1, PTM1, PQM1, PLM1, PIM1, PAM1,&
  & PAPHM1, PAPM1, PGEOM1, PGEOH  , &
  & ZKMFL   , PKHFL   , PKQFL   , PMFLX  , &
  & ZEXTR2  , IFLDX2  , ZEXTRA  , ILEVX  , IFLDX , &                  
  & PUUH, PVUH, ZSLGUH  , PQTUH   , PTHTVUH, ZFRACB  , &
  & ZZPTOP  , IPTOP   , ZZPLCL  , IPLCL  , IPLZB   , &
  & ZWUAVG, ZRICUI, ZMCU, &
  & ZPFPLVL, ZPFPLVN, &
  & ZBIR, LLODNODECP, LLODRUNDRY, IPBLTYPE, ZWQT, ZWQT2, &
  & KGFL_EZDIAG, PEZDIAG )


! Convert SLGUH to THLUH
!!!! The transformation from sl to thetal is approximate because in MesoNH we use
!!!!  cp moist and the latente corresponding the T of the env,
!!!!  but in VDFHGHT we use dry cp and constant latent heat.
ZRSCP=RD/RCPD
ZINVATM=1/RATM

DO JDRAFT=2,KDRAFT
  DO JLEV=0,KLEV
    DO JLON=KIDIA,KFDIA
      PTHLUH(JLON,JLEV,JDRAFT) = MAX(0._JPRB,(ZSLGUH (JLON,JLEV,JDRAFT) &
 &     -  PGEOH(JLON,JLEV)) )  / ((max(PAPHM1(JLON,JLEV),1._JPRB)*ZINVATM)**ZRSCP) / RCPD 
    ENDDO
  ENDDO
ENDDO

PQCUH=0._JPRB
PQIUH=0._JPRB

!  Calculate tendencies in qv, and T due to vertical flux
!  divergence of updraft precipitation (snow and rain), i.e. ZPFPLVL and ZPFPLVN

DO JLEV=2,KLEV
  DO JLON=KIDIA,KFDIA
    ZINVDZRHO=RG/(PAPHM1(JLON,JLEV)-PAPHM1(JLON,JLEV-1))
    
    PTENDQVUP(JLON,JLEV)= - (ZPFPLVL(JLON,JLEV) - ZPFPLVL(JLON,JLEV-1))*ZINVDZRHO &
 &                        - (ZPFPLVN(JLON,JLEV) - ZPFPLVN(JLON,JLEV-1))*ZINVDZRHO
    PTENDTUP(JLON,JLEV)=  (ZPFPLVL(JLON,JLEV) - ZPFPLVL(JLON,JLEV-1))*ZINVDZRHO &
 &                       *RLVTT/RCPD  & 
 &                        +  (ZPFPLVN(JLON,JLEV) - ZPFPLVN(JLON,JLEV-1))*ZINVDZRHO &
 &                       *RLSTT/RCPD  
  ENDDO
ENDDO
 
DO JLON=KIDIA,KFDIA
  PSURFPREP(JLON)=ZPFPLVL(JLON,KLEV)
  PSURFSNOW(JLON)=ZPFPLVN(JLON,KLEV)
ENDDO

! DEALLOCATE LOCAL OUTPUT ARRAYS
DEALLOCATE(ZEXTR2,ZEXTRA)

IF (LHOOK) CALL DR_HOOK('VDFHGHTHL',1,ZHOOK_HANDLE)
END SUBROUTINE VDFHGHTHL
