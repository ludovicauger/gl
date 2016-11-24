SUBROUTINE CULIGHTAD &
 & ( KIDIA ,  KFDIA,   KLON,    KLEV,  PGAW, PGELAT, &
! Trajectory.
 &   PAP5,     PAPH5  ,  PAPHI5,   PAPHIF5,  LDLAND,&
 &   PT5    ,  PLU5   ,  PMFU5,    PCAPE5, &
 &   PFPLCL5,  PFPLCN5,&
 &   LDCUM ,  KCBOT ,  KCTOP,&
 &   PLIGH_TOT5,  PLIGH_CTG5,  PCTOPH5, &
 &   PPRECMX5, PICE5,   PCDEPTH5,  PWMFU5, &
! Perturbations.
 &   PAP,     PAPH  ,  PAPHI,   PAPHIF, &
 &   PT    ,  PLU   ,  PMFU,    PCAPE, &
 &   PFPLCL,  PFPLCN,&
 &   PLIGH_TOT,  PLIGH_CTG,  PCTOPH, &
 &   PPRECMX, PICE,   PCDEPTH,  PWMFU) 

!    THIS ROUTINE CALCULATES LIGHTNING FLASH RATES (ADJOINT VERSION).

!    P. Lopez     ECMWF   (08/2015)
!
!
!    PURPOSE.
!    --------
!    TO CALCULATE LIGHTNING FLASH RATES (FLASHES/KM2/DAY)
!    FROM INFORMATION COMING FROM THE CONVECTION SCHEME.
!    TOTAL AND CLOUD-TO-GROUND FLASH RATES ARE COMPUTED.
!    Partly inspired from Kurz and Grewe (2002).
! 
!    The following lightning parameterizations are available:
!
!      NLIMODE = 1  -> Lopez, 2005, version 1.
!                2  -> Lopez, 2005, version 2.
!                3  -> Lopez, 2005, version 3.
!                4  -> TM5 Meijer, 2001.
!                5  -> Price and Rind, 1993.
!                6  -> Lopez, 2015, latest version.
!                7  -> Grewe et al., 2001.
!                8  -> Allen and Prickering, 2002.

!    INTERFACE
!    ---------
!    THIS ROUTINE IS CALLED FROM *CALLPARAD*.

!    METHOD.
!    -------
!    

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):
!
!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KLEV*         NUMBER OF LEVELS

! Trajectory.
! ===========

!    INPUT PARAMETERS (REAL):

!    *PGAW*         GAUSSIAN WEIGHTS Reduced ~ grid box area
!    *PAP5*         PRESSURE ON FULL LEVELS                PA
!    *PAPH5*        PRESSURE ON HALF LEVELS                PA
!    *PAPHI5*       GEOPOTENTIAL ON HALF LEVELS            M2/S2
!    *PAPHIF5*      GEOPOTENTIAL ON FULL LEVELS            M2/S2
!    *PT5*          TEMPERATURE                            K
!    *PLU5*         CONVECTIVE CLOUD CONDENSATE            KG/KG
!    *PMFU5*        CONVECTIVE UPDRAUGHT MASS FLUX         KG/(SM2)
!    *PFPLCL5*      CONVECTIVE RAIN FLUX                   KG/(SM2)
!    *PFPLCN5*      CONVECTIVE SNOW FLUX                   KG/(SM2)
!    *PGELAT*       Latitude (radians) 
!    *PCAPE5*       CONVECTIVE AVAILABLE POTENTIAL ENERGY  J/KG

!    INPUT PARAMETERS (LOGICAL):
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDLAND*       LAND-SEA MASK 

!    INPUT PARAMETERS (INTEGER):

!    *KCBOT*       CONVECTIVE CLOUD BASE LEVEL     
!    *KCTOP*       CONVECTIVE CLOUD TOP LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PLIGH_TOT5*   TOTAL LIGHTNING FLASH RATES               FL/KM2/DAY
!    *PLIGH_CTG5*   CLOUD-TO-GROUND LIGHTNING FLASH RATES     FL/KM2/DAY
!    *PCTOPH5*      CONVECTIVE CLOUD TOP HEIGHT               KM
!    *PPRECMX5*     MAXIMUM CONVECTIVE PRECIPITATION IN THE   KG/(SM2)
!                   VERTICAL.
!    *PICE5*        TOTAL CONVECTIVE CLOUD ICE CONTENT        KG/M2 
!    *PCDEPTH5*     DEPTH OF CLOUD ABOVE FREEZING LEVEL       KM 
!    *PWMFU5*       MEAN UPDRAUGHT MASS FLUX                  M/S

! Perturbations.
! ==============

!    INPUT PARAMETERS (REAL):

!    *PAP*          PRESSURE ON FULL LEVELS                PA
!    *PAPH*         PRESSURE ON HALF LEVELS                PA
!    *PAPHI*        GEOPOTENTIAL ON HALF LEVELS            M2/S2
!    *PAPHIF*       GEOPOTENTIAL ON FULL LEVELS            M2/S2
!    *PT*           TEMPERATURE                            K
!    *PLU*          CONVECTIVE CLOUD CONDENSATE            KG/KG
!    *PMFU*         CONVECTIVE UPDRAUGHT MASS FLUX         KG/(SM2)
!    *PFPLCL*       CONVECTIVE RAIN FLUX                   KG/(SM2)
!    *PFPLCN*       CONVECTIVE SNOW FLUX                   KG/(SM2)
!    *PCAPE*        CONVECTIVE AVAILABLE POTENTIAL ENERGY  J/KG

!    OUTPUT PARAMETERS (REAL):

!    *PLIGH_TOT*    TOTAL LIGHTNING FLASH RATES               FL/KM2/DAY
!    *PLIGH_CTG*    CLOUD-TO-GROUND LIGHTNING FLASH RATES     FL/KM2/DAY
!    *PCTOPH*       CONVECTIVE CLOUD TOP HEIGHT               KM
!    *PPRECMX*      MAXIMUM CONVECTIVE PRECIPITATION IN THE   KG/(SM2)
!                   VERTICAL.
!    *PICE*         TOTAL CONVECTIVE CLOUD ICE CONTENT        KG/M2 
!    *PCDEPTH*      DEPTH OF CLOUD ABOVE FREEZING LEVEL       KM 
!    *PWMFU*        MEAN UPDRAUGHT MASS FLUX                  M/S

!    EXTERNALS
!    ---------

!    MODIFICATIONS
!    -------------
!
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RLVTT    ,RLSTT    ,RTT      ,&
          &           RD       ,RPI      ,RA       ,RDAYI
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
          & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
          & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
          & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOMDYNCORE, ONLY : RPLRG
USE YOEPHY    , ONLY : YREPHY


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAW(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(KLON) 
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON)  
LOGICAL           ,INTENT(IN)    :: LDLAND(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON)  
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTOP(KLON) 

! Trajectory
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI5(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCAPE5(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCL5(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPLCN5(KLON,0:KLEV)  
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_TOT5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLIGH_CTG5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCTOPH5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPRECMX5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PICE5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCDEPTH5(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWMFU5(KLON)

! Perturbations
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAPH(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAPHI(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFU(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCAPE(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPLCL(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPLCN(KLON,0:KLEV)  
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLIGH_TOT(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLIGH_CTG(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTOPH(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPRECMX(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PICE(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDEPTH(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWMFU(KLON)

!             LOCAL STORAGE
!             ----- -------

INTEGER(KIND=JPIM) :: JK, JL, IFREEZ, IFREEZ25, IFREEZ15
INTEGER(KIND=JPIM) :: ILEVTOPG, ILEVBOTG

REAL(KIND=JPRB) :: ZGEO2KM, Z1G, ZAREA_REF, ZAREA(KLON), ZA
REAL(KIND=JPRB) :: ZSQRT15(KLON), ZSQRT25(KLON), Z1RHO5, ZBETA

REAL(KIND=JPRB) :: ZBASHG5(KLON), ZQL5(KLON,KLEV), ZQL25(KLON,KLEV), ZFACT5(KLON)
REAL(KIND=JPRB) :: ZPCTG5(KLON), ZPCTG15(KLON), ZDEPTH5(KLON), ZRHO5(KLON,KLEV), ZALFA5(KLON,KLEV) 
REAL(KIND=JPRB) :: ZCDEPTH5(KLON), ZCHARGE5(KLON), ZPREC_CV5(KLON), ZCBASEH5(KLON)
REAL(KIND=JPRB) :: ZQGRAUP5(KLON,KLEV), ZQSNOW5(KLON,KLEV), ZPFROZEN5(KLON,KLEV)
REAL(KIND=JPRB) :: ZCOLDDPT5(KLON), ZLIGH_CTG15(KLON), ZWMFU15(KLON)

REAL(KIND=JPRB) :: ZQL, ZQL2, ZFACT
REAL(KIND=JPRB) :: ZPCTG, ZDEPTH, ZRHO, ZALFA
REAL(KIND=JPRB) :: ZCDEPTH(KLON), ZCHARGE(KLON), ZPREC_CV(KLON), ZCBASEH(KLON)
REAL(KIND=JPRB) :: ZQGRAUP, ZQSNOW, ZPFROZEN, ZCOLDDPT, ZHBMAX

REAL(KIND=JPRB) :: ZHOOK_HANDLE 

LOGICAL :: LLTEST1(KLON,KLEV), LLTEST2(KLON,KLEV), LLTEST3(KLON), LLTEST4(KLON,KLEV)

#include "fcttre.func.h"
#include "fcttread.func.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CULIGHTAD',0,ZHOOK_HANDLE)

ASSOCIATE(NLIMODE=>YREPHY%NLIMODE)

!----------------------------------------------------------------------
!     0.           INITIALIZE CONSTANTS AND FIELDS
!----------------------------------------------------------------------

ZHBMAX = 1.8_JPRB
Z1G=1.0_JPRB/RG
ZGEO2KM=0.001_JPRB*Z1G

! Initializations
PLIGH_TOT5(:)=0.0_JPRB
PLIGH_CTG5(:)=0.0_JPRB
PCTOPH5(:)=-99.0_JPRB
PPRECMX5(:)=0.0_JPRB
PICE5(:)=0.0_JPRB
PCDEPTH5(:)=0.0_JPRB
PWMFU5(:)=-99.0_JPRB
ZCDEPTH5(:)=0.0_JPRB
ZCHARGE5(:)=0.0_JPRB
ZPREC_CV5(:)=0.0_JPRB
ZCBASEH5(:)=-99.0_JPRB
LLTEST1(:,:)=.FALSE.

! grid box size in km**2 
ZAREA(KIDIA:KFDIA)=1.0E-6_JPRB*4.0_JPRB*RPI*RA*RA*PGAW(KIDIA:KFDIA)
! see Allen and Pickering JGR, 2002, 2.0 x 2.5 reference grid box centred at 30 deg latitude.
!LOP:Incorrect ZAREA_REF=(20000.0/FLOAT(90))*(20000.0/FLOAT(72)) 
ZAREA_REF=(20015.1_JPRB/90.0_JPRB)*(17333.6_JPRB/72.0_JPRB) 

!----------------------------------------------------------------------
!     1.           CALCULATE LIGHTNING FLASH RATES
!----------------------------------------------------------------------

DO JL=KIDIA,KFDIA

  IF (LDCUM(JL) .AND. KCTOP(JL) >= 1 .AND. KCTOP(JL) <= KLEV) THEN

! Compute lightning occurrences only if cloud base height is below 
! 4 km and if convective precipitation is present at least at one level
! between cloud base and cloud top.

    ZBASHG5(JL) =(PAPHIF5(JL,KCBOT(JL))-PAPHIF5(JL,KLEV))*ZGEO2KM

    DO JK=KCTOP(JL),KCBOT(JL)
      LLTEST4(JL,JK) = ((PFPLCL5(JL,JK) + PFPLCN5(JL,JK)) > PPRECMX5(JL))
      IF (LLTEST4(JL,JK)) THEN
        PPRECMX5(JL) = PFPLCL5(JL,JK) + PFPLCN5(JL,JK)
      ENDIF
    ENDDO

! naj is this cloud base < 4 km OK for TM5's and MOZART's parameterisations ?
    IF (ZBASHG5(JL) < (4.0_JPRB/RPLRG) .AND. PPRECMX5(JL) > 1.E-10_JPRB) THEN
      IFREEZ=-1
      IFREEZ25=-1
      IFREEZ15=-1
      DO JK=KLEV,1,-1
        IF (PT5(JL,JK) <= RTT .AND. IFREEZ == -1) IFREEZ=JK  ! below 0C
        IF (PT5(JL,JK) <= RTT - 25.0_JPRB  .AND. IFREEZ25 == -1) IFREEZ25=JK ! below -25C
        IF (PT5(JL,JK) <= RTT - 15.0_JPRB  .AND. IFREEZ15 == -1) IFREEZ15=JK ! below -15C
      ENDDO

!LOP Moved here.
      ! Total cloud depth
      PCTOPH5(JL)=MAX((PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,KCBOT(JL)))*ZGEO2KM, 0.0_JPRB)

      ! Cold cloud depth
      PCDEPTH5(JL)=MAX((PAPHI5(JL,KCTOP(JL))-PAPHI5(JL,IFREEZ))*ZGEO2KM, 0.0_JPRB)

      LLTEST3(JL) = (PCDEPTH5(JL) > PCTOPH5(JL))
      PCDEPTH5(JL)=MIN(PCDEPTH5(JL),PCTOPH5(JL))
!LOP

      ! Diagnose updraft velocity for lightning formulae.

      IF ( NLIMODE <= 3 .OR. NLIMODE == 7 ) THEN
        PWMFU5(JL)=0.0_JPRB
        ZDEPTH5(JL)=0.0_JPRB
        DO JK=KCTOP(JL),KCBOT(JL)
          IF (PMFU5(JL,JK) > 0.0_JPRB) THEN
            ZRHO5(JL,JK)=PAP5(JL,JK)/(RD*PT5(JL,JK))
            ZDEPTH5(JL)=ZDEPTH5(JL)+(PAPHI5(JL,JK-1)-PAPHI5(JL,JK))
            Z1RHO5 = 1.0_JPRB / ZRHO5(JL,JK)
            PWMFU5(JL)=PWMFU5(JL)+PMFU5(JL,JK)*(PAPHI5(JL,JK-1)-PAPHI5(JL,JK))*Z1RHO5
          ENDIF
        ENDDO
        ZWMFU15(JL) = PWMFU5(JL) 
        IF (ZDEPTH5(JL) > 0.0_JPRB) THEN
          PWMFU5(JL)=PWMFU5(JL)/ZDEPTH5(JL)
        ELSE
          PWMFU5(JL)=-99.0_JPRB
        ENDIF
      ENDIF

      IF ( NLIMODE <= 3 ) THEN
        ! Total convective cloud ice.
        DO JK=1,KLEV
          ZALFA5(JL,JK) = FOEALFCU(PT5(JL,JK))
          ZQL5(JL,JK) = PLU5(JL,JK) * (1.0_JPRB-ZALFA5(JL,JK))
          LLTEST2(JL,JK) = (ZQL5(JL,JK) < 0.0_JPRB)
          IF (LLTEST2(JL,JK)) THEN
            ZQL5(JL,JK) = 0.0_JPRB
          ENDIF
          PICE5(JL) = PICE5(JL) +  ZQL5(JL,JK) * (PAPH5(JL,JK)-PAPH5(JL,JK-1)) * Z1G
        ENDDO
      ENDIF

      IF ( NLIMODE == 6 ) THEN

        ILEVTOPG = MAX(IFREEZ25,KCTOP(JL))
        ILEVBOTG = MIN(IFREEZ,KCBOT(JL))

        ! Convective cloud base height.
        ZCBASEH5(JL)=MAX(0.0_JPRB,(PAPHI5(JL,KCBOT(JL))-PAPHI5(JL,KLEV))*ZGEO2KM)

        ! Convective cloud depth.
        ZCDEPTH5(JL)=MAX(0.0_JPRB,(PAPHI5(JL,KCTOP(JL))-PAPHI5(JL,KCBOT(JL)))*ZGEO2KM)

        ! Land/sea-dependent factor for the partitioning of frozen precipitation into graupel and snow.
        IF (LDLAND(JL)) THEN
          ZBETA = 0.70_JPRB
        ELSE
          ZBETA = 0.45_JPRB
        ENDIF

        ! Electric charge production rate.
        DO JK=ILEVTOPG,ILEVBOTG
          ZRHO5(JL,JK) = PAP5(JL,JK)/(RD*PT5(JL,JK))
          ! Fraction of frozen precipitation flux in the form of graupel inside this layer.
          ZPFROZEN5(JL,JK) = MAX(0.0_JPRB, PFPLCN5(JL,JK))
          ZQGRAUP5(JL,JK) = ZBETA * ZPFROZEN5(JL,JK) / (ZRHO5(JL,JK) * 3.0_JPRB)
          ZQSNOW5(JL,JK) = (1.0_JPRB - ZBETA) * ZPFROZEN5(JL,JK) / (ZRHO5(JL,JK) * 0.5_JPRB)
          ZQL25(JL,JK) = PLU5(JL,JK) + ZQSNOW5(JL,JK)
          LLTEST1(JL,JK) = (ZQL25(JL,JK) < 0.0_JPRB)
          IF (LLTEST1(JL,JK)) THEN
            ZQL25(JL,JK) = 0.0_JPRB
          ENDIF
          ZCHARGE5(JL) = ZCHARGE5(JL) + ZQGRAUP5(JL,JK) * ZQL25(JL,JK) * (PAPH5(JL,JK)-PAPH5(JL,JK-1)) * Z1G
        ENDDO

      ENDIF

      IF ( NLIMODE == 8 ) THEN
        ! For Allen and Prickering (2002) param.
        ! Total convective surface precipitation (in mm/day; capped at 90 mm/day).
        ZPREC_CV5(JL) = MIN((PFPLCL5(JL,KLEV) + PFPLCN5(JL,KLEV)) * 86400.0_JPRB, 90.0_JPRB) 
      ENDIF

! Lightning flash rates.

      IF ( NLIMODE == 1 ) THEN
        ! PL seems TechMemo code.
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.5_JPRB .AND. &
          & PWMFU5(JL) > 0.0_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 3.1E-01_JPRB
          ELSE
            ZA = 1.3E-02_JPRB
          ENDIF
          PLIGH_TOT5(JL)=ZA*PICE5(JL)*PWMFU5(JL)*PCDEPTH5(JL)
        ENDIF

      ELSEIF ( NLIMODE == 2 ) THEN
        ! PL was commented out. 
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.7_JPRB .AND. &
          & PCTOPH5(JL) > 5.0_JPRB .AND. PWMFU5(JL) > 0.05_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 6.5E-01_JPRB
          ELSE
            ZA = 8.0E-02_JPRB
          ENDIF
          PLIGH_TOT5(JL)=ZA*PICE5(JL)*PWMFU5(JL)*PCDEPTH5(JL)
        ENDIF

      ELSEIF ( NLIMODE == 3 ) THEN
        ! PL version in code as is. 
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.7_JPRB .AND. &
          & PCTOPH5(JL) > 5.0_JPRB .AND. PWMFU5(JL) > 0.05_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 4.5E-03_JPRB
          ELSE
            ZA = 6.6E-04_JPRB
          ENDIF
          PLIGH_TOT5(JL)=ZA*(PICE5(JL)*PCDEPTH5(JL))**2.0_JPRB*PWMFU5(JL)**0.5_JPRB
        ENDIF

      ELSEIF ( NLIMODE == 4 ) THEN
        ! TM5 Meijer 2001.
        IF ( PCTOPH5(JL) > 5.0_JPRB .AND. IFREEZ25 > 0 ) THEN
          IF (LDLAND(JL)) THEN
            ZA = 1.0_JPRB
          ELSE
            ZA = 0.1_JPRB
          ENDIF
          PLIGH_TOT5(JL)= ZA * (5.0_JPRB * 4.0E6_JPRB * PFPLCL5(JL,KLEV) * 1.0E-9_JPRB * RDAYI) 
        ENDIF

      ELSEIF ( NLIMODE == 5 ) THEN
        ! Price and Rind 1993 as coded in mozart/ Base/mo_hook.F90 
        ! Flash rate in flashes / min -> convert to /(day*km2)
        IF ( IFREEZ > 0 ) THEN
          ZA = 24.0_JPRB * 60.0_JPRB / ZAREA(JL)
          IF (LDLAND(JL)) THEN
            PLIGH_TOT5(JL) = 3.44E-5_JPRB * PCTOPH5(JL)**4.9_JPRB * ZA 
          ELSE
            PLIGH_TOT5(JL) = 6.4E-4_JPRB * PCTOPH5(JL)**1.73_JPRB * ZA  
          ENDIF
        ENDIF  

      ELSEIF ( NLIMODE == 6 ) THEN
        ! New lightning parameterization (Ph. Lopez, 2015; flash/km2/day).
        IF (ZCDEPTH5(JL) > 4.0_JPRB .AND. PCAPE5(JL) > 175._JPRB .AND. ZCBASEH5(JL) > 0.1_JPRB .AND. &
          & KCTOP(JL) < IFREEZ15 .AND. PCDEPTH5(JL) > 1.0_JPRB) THEN
          ZA = 32.4021_JPRB
          ZSQRT15(JL) = SQRT(PCAPE5(JL)) 
          IF (ZCBASEH5(JL) < ZHBMAX) THEN
            PLIGH_TOT5(JL) = ZA * ZCHARGE5(JL) * ZSQRT15(JL) * ZCBASEH5(JL)**2
          ELSE
            PLIGH_TOT5(JL) = ZA * ZCHARGE5(JL) * ZSQRT15(JL) * ZHBMAX**2
          ENDIF
        ENDIF

      ELSEIF ( NLIMODE == 7 ) THEN
        ! Grewe et al. (2001). 
        ! Flash rate in flashes/min  -> convert to flashes/(day*km2).
        IF (PWMFU5(JL) > 0.0_JPRB) THEN
          ZA = 1.54E-5_JPRB * (1440.0_JPRB / ZAREA(JL))
          ZSQRT25(JL) = SQRT(PCTOPH5(JL) * 1000.0_JPRB)
          PLIGH_TOT5(JL)= ZA * (PWMFU5(JL) * ZSQRT25(JL))**4.9_JPRB 
        ENDIF

      ELSEIF ( NLIMODE == 8 ) THEN
        ! Allen and Pickering (2002). 
        ! Note: This parameterization actually computes cloud-to-ground lightning.
        IF ( ZPREC_CV5(JL) > 7.0_JPRB ) THEN
          IF (LDLAND(JL)) THEN
            PLIGH_CTG5(JL) = 3.75E-2_JPRB - 4.76E-2_JPRB * ZPREC_CV5(JL) + 5.41E-3_JPRB * ZPREC_CV5(JL)**2 &
                         & + 3.21E-4_JPRB * ZPREC_CV5(JL)**3 - 2.93E-6_JPRB * ZPREC_CV5(JL)**4 
          ELSE
            PLIGH_CTG5(JL) = 5.23E-2_JPRB - 4.80E-2_JPRB * ZPREC_CV5(JL) + 5.45E-3_JPRB * ZPREC_CV5(JL)**2 &
                         & + 3.68E-5_JPRB * ZPREC_CV5(JL)**3 - 2.42E-7_JPRB * ZPREC_CV5(JL)**4 
          ENDIF

          ZLIGH_CTG15(JL) = PLIGH_CTG5(JL)
          PLIGH_CTG5(JL) = MAX(PLIGH_CTG5(JL),0.0_JPRB)

          ! Cloud-to-ground flash rate in flashes/min  -> convert to flashes/(day*km2).
          PLIGH_CTG5(JL) = PLIGH_CTG5(JL) * (1440.0_JPRB / ZAREA_REF)

          ! Convert to total lightning using Price and Rind (1994).
          ZCOLDDPT5(JL) = MAX(PCDEPTH5(JL),5.5_JPRB) 
          IF ( ZCOLDDPT5(JL) < 14.0_JPRB ) THEN
            ZFACT5(JL) = 0.021_JPRB*(ZCOLDDPT5(JL)**4) & 
                &  - 0.648_JPRB*(ZCOLDDPT5(JL)**3) &
                &  + 7.49_JPRB *(ZCOLDDPT5(JL)**2) &
                &  - 36.54_JPRB* ZCOLDDPT5(JL) &
                &  + 64.09_JPRB
            ZPCTG15(JL) = 1.0_JPRB / ZFACT5(JL)
            ZPCTG5(JL) = MAX(ZPCTG15(JL),0.0_JPRB)
          ELSE
            ZPCTG5(JL) = 0.02_JPRB 
          ENDIF

          ! Total flash rate in flashes/(day*km2).
          PLIGH_TOT5(JL) = PLIGH_CTG5(JL) / ZPCTG5(JL)
        ENDIF
      ENDIF 

! Cloud-to-ground lightning frequency as a function of depth of cloud
! cold sector (if higher than 5.5 km and less than 14 km).
! Note: if using Allen and Pickering (2002), CTG should already be available.

      IF ( NLIMODE /= 8 ) THEN
        IF ( PCDEPTH5(JL) > 5.5_JPRB .AND. PCDEPTH5(JL) < 14.0_JPRB ) THEN
          ZFACT5(JL) = 0.021_JPRB*(PCDEPTH5(JL)**4) & 
              &  - 0.648_JPRB*(PCDEPTH5(JL)**3) &
              &  + 7.49_JPRB *(PCDEPTH5(JL)**2) &
              &  - 36.54_JPRB* PCDEPTH5(JL) &
              &  + 64.09_JPRB
          ZPCTG5(JL) = 1.0_JPRB / ZFACT5(JL)
          PLIGH_CTG5(JL) = ZPCTG5(JL) * PLIGH_TOT5(JL)
        ELSE
          PLIGH_CTG5(JL) = PLIGH_TOT5(JL) 
        ENDIF
      ENDIF

    ENDIF
  ENDIF
ENDDO

!==================================================================================
!                               ADJOINT COMPUTATIONS
!==================================================================================

! Initialization of adjoint arrays.

ZCDEPTH(:) = 0.0_JPRB
ZCHARGE(:) = 0.0_JPRB
ZCBASEH(:) = 0.0_JPRB
ZPREC_CV(:) = 0.0_JPRB
PLIGH_CTG(:) = 0.0_JPRB
PWMFU(:) = 0.0_JPRB
PCTOPH(:) = 0.0_JPRB
PPRECMX(:) = 0.0_JPRB
PICE(:) = 0.0_JPRB
PCDEPTH(:) = 0.0_JPRB

!----------------------------------------------------------------------
!     1.           CALCULATE LIGHTNING FLASH RATES
!----------------------------------------------------------------------

DO JL=KIDIA,KFDIA

  IF (LDCUM(JL) .AND. KCTOP(JL) >= 1 .AND. KCTOP(JL) <= KLEV) THEN

! naj is this cloud base < 4 km OK for TM5's and MOZART's parameterisations ?
    IF (ZBASHG5(JL) < (4.0_JPRB/RPLRG) .AND. PPRECMX5(JL) > 1.E-10_JPRB) THEN

! Recompute trajectory stuff.
      IFREEZ=-1
      IFREEZ25=-1
      IFREEZ15=-1
      DO JK=KLEV,1,-1
        IF (PT5(JL,JK) <= RTT .AND. IFREEZ == -1) IFREEZ=JK  ! below 0C
        IF (PT5(JL,JK) <= RTT - 25.0_JPRB  .AND. IFREEZ25 == -1) IFREEZ25=JK ! below -25C
        IF (PT5(JL,JK) <= RTT - 15.0_JPRB  .AND. IFREEZ15 == -1) IFREEZ15=JK ! below -15C
      ENDDO

! Lightning flash rates.

! Cloud-to-ground lightning frequency as a function of depth of cloud
! cold sector (if higher than 5.5 km and less than 14 km).
! Note: if using Allen and Pickering (2002), CTG should already be available.

      IF ( NLIMODE /= 8 ) THEN
        IF ( PCDEPTH5(JL) > 5.5_JPRB .AND. PCDEPTH5(JL) < 14.0_JPRB ) THEN

          ZPCTG = PLIGH_TOT5(JL) * PLIGH_CTG(JL)
          PLIGH_TOT(JL) = PLIGH_TOT(JL) + ZPCTG5(JL) * PLIGH_CTG(JL)
          PLIGH_CTG(JL) = 0.0_JPRB

          ZFACT = - ZPCTG / ZFACT5(JL)**2

          PCDEPTH(JL) = PCDEPTH(JL) &
                    & + ( 0.021_JPRB*4.0_JPRB*(PCDEPTH5(JL)**3) & 
                    &  -  0.648_JPRB*3.0_JPRB*(PCDEPTH5(JL)**2) &
                    &  +  7.49_JPRB *2.0_JPRB* PCDEPTH5(JL)     &
                    &  -  36.54_JPRB ) * ZFACT      

        ELSE
          PLIGH_TOT(JL) = PLIGH_TOT(JL) + PLIGH_CTG(JL)
          PLIGH_CTG(JL) = 0.0_JPRB
        ENDIF
      ENDIF

      IF ( NLIMODE == 1 ) THEN
        ! PL seems TechMemo code.
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.5_JPRB .AND. &
          & PWMFU5(JL) > 0.0_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 3.1E-01_JPRB
          ELSE
            ZA = 1.3E-02_JPRB
          ENDIF

          PICE(JL)    = PICE(JL)    + ZA * PWMFU5(JL) * PCDEPTH5(JL) * PLIGH_TOT(JL)
          PWMFU(JL)   = PWMFU (JL)  + ZA * PICE5(JL)  * PCDEPTH5(JL) * PLIGH_TOT(JL)
          PCDEPTH(JL) = PCDEPTH(JL) + ZA * PICE5(JL)  * PWMFU5(JL)   * PLIGH_TOT(JL)
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF

      ELSEIF ( NLIMODE == 2 ) THEN
        ! PL was commented out. 
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.7_JPRB .AND. &
          & PCTOPH5(JL) > 5.0_JPRB .AND. PWMFU5(JL) > 0.05_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 6.5E-01_JPRB
          ELSE
            ZA = 8.0E-02_JPRB
          ENDIF

          PICE(JL)    = PICE(JL)    + ZA * PWMFU5(JL) * PCDEPTH5(JL) * PLIGH_TOT(JL)
          PWMFU(JL)   = PWMFU (JL)  + ZA * PICE5(JL)  * PCDEPTH5(JL) * PLIGH_TOT(JL)
          PCDEPTH(JL) = PCDEPTH(JL) + ZA * PICE5(JL)  * PWMFU5(JL)   * PLIGH_TOT(JL)
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF

      ELSEIF ( NLIMODE == 3 ) THEN
        ! PL version in code as is. 
        IF (PCDEPTH5(JL) > 1.0_JPRB .AND. (PCTOPH5(JL)-PCDEPTH5(JL)) > 0.7_JPRB .AND. &
          & PCTOPH5(JL) > 5.0_JPRB .AND. PWMFU5(JL) > 0.05_JPRB) THEN
          IF (LDLAND(JL)) THEN
            ZA = 4.5E-03_JPRB
          ELSE
            ZA = 6.6E-04_JPRB
          ENDIF

          PICE(JL) = PICE(JL) + PLIGH_TOT(JL) * ZA * 2.0_JPRB * PCDEPTH5(JL) &
                 & * (PICE5(JL)*PCDEPTH5(JL)) * PWMFU5(JL)**0.5_JPRB
          PCDEPTH(JL) = PCDEPTH(JL) + PLIGH_TOT(JL) * ZA * 2.0_JPRB * PICE5(JL) &
                    & * (PICE5(JL)*PCDEPTH5(JL)) * PWMFU5(JL)**0.5_JPRB
          PWMFU(JL) = PWMFU (JL)+ PLIGH_TOT(JL) * ZA * 0.5_JPRB * (PICE5(JL)*PCDEPTH5(JL))**2.0_JPRB &
                  & / PWMFU5(JL)**0.5_JPRB
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF

      ELSEIF ( NLIMODE == 4 ) THEN
        ! TM5 Meijer 2001.
        IF ( PCTOPH5(JL) > 5.0_JPRB .AND. IFREEZ25 > 0 ) THEN
          IF (LDLAND(JL)) THEN
            ZA = 1.0_JPRB
          ELSE
            ZA = 0.1_JPRB
          ENDIF
          
          PFPLCL(JL,KLEV) = PFPLCL(JL,KLEV) + ZA * (5.0_JPRB * 4.0E6_JPRB * 1.0E-9_JPRB * RDAYI) * PLIGH_TOT(JL) 
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF

      ELSEIF ( NLIMODE == 5 ) THEN
        ! Price and Rind 1993 as coded in mozart/ Base/mo_hook.F90 
        ! Flash rate in flashes / min -> convert to /(day*km2)
        IF ( IFREEZ > 0 ) THEN
          ZA = 24.0_JPRB * 60.0_JPRB / ZAREA(JL)
          IF (LDLAND(JL)) THEN
            PCTOPH(JL) = PCTOPH(JL) + 3.44E-5_JPRB * 4.9_JPRB * PCTOPH5(JL)**3.9_JPRB * ZA * PLIGH_TOT(JL) 
          ELSE
            PCTOPH(JL) = PCTOPH(JL) + 6.4E-4_JPRB * 1.73_JPRB * PCTOPH5(JL)**0.73_JPRB * ZA * PLIGH_TOT(JL)
          ENDIF
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF  

      ELSEIF ( NLIMODE == 6 ) THEN
        ! New lightning parameterization (Ph. Lopez, 2015; flash/km2/day).
        IF (ZCDEPTH5(JL) > 4.0_JPRB .AND. PCAPE5(JL) > 175._JPRB .AND. ZCBASEH5(JL) > 0.1_JPRB .AND. &
          & KCTOP(JL) < IFREEZ15 .AND. PCDEPTH5(JL) > 1.0_JPRB) THEN
          ZA = 32.4021_JPRB
          IF (ZCBASEH5(JL) < ZHBMAX) THEN
            ZCHARGE(JL) = ZCHARGE(JL) + ZA * ZSQRT15(JL) * ZCBASEH5(JL)**2 * PLIGH_TOT(JL)
            PCAPE(JL)   = PCAPE(JL)   + ZA * ZCHARGE5(JL) * 0.5_JPRB / ZSQRT15(JL) * ZCBASEH5(JL)**2 * PLIGH_TOT(JL)
            ZCBASEH(JL) = ZCBASEH(JL) + ZA * ZCHARGE5(JL) * ZSQRT15(JL) * 2.0_JPRB * ZCBASEH5(JL) * PLIGH_TOT(JL)
          ELSE
            ZCHARGE(JL) = ZCHARGE(JL) + ZA * ZSQRT15(JL) * ZHBMAX**2 * PLIGH_TOT(JL)
            PCAPE(JL)   = PCAPE(JL)   + ZA * ZCHARGE5(JL) * 0.5_JPRB / ZSQRT15(JL) * ZHBMAX**2 * PLIGH_TOT(JL)
          ENDIF
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF

      ELSEIF ( NLIMODE ==  7 ) THEN
        ! Grewe et al. (2001). 
        ! Flash rate in flashes/min  -> convert to flashes/(day*km2).
        IF (PWMFU5(JL) > 0.0_JPRB) THEN
          ZA = 1.54E-5_JPRB * (1440.0_JPRB / ZAREA(JL))

          PWMFU(JL)  = PWMFU(JL)  + ZA * 4.9_JPRB * PWMFU5(JL)**3.9_JPRB * ZSQRT25(JL)**2.9_JPRB &
                   & * (PCTOPH5(JL) * 1000.0_JPRB) * PLIGH_TOT(JL)
          PCTOPH(JL) = PCTOPH(JL) + ZA * 4.9_JPRB * PWMFU5(JL)**3.9_JPRB * ZSQRT25(JL)**2.9_JPRB &
                   & * 0.5_JPRB * PWMFU5(JL) * 1000.0_JPRB * PLIGH_TOT(JL)
          PLIGH_TOT(JL) = 0.0_JPRB
        ENDIF

      ELSEIF ( NLIMODE == 8 ) THEN
        ! Allen and Pickering (2002). 
        ! Note: This parameterization actually computes cloud-to-ground lightning.
        IF ( ZPREC_CV5(JL) > 7.0_JPRB ) THEN

          ZCOLDDPT = 0.0_JPRB

          ! Convert to total lightning using Price and Rind (1994).

          ! Total flash rate in flashes/(day*km2).
          PLIGH_CTG(JL) = PLIGH_CTG(JL) + PLIGH_TOT(JL) / ZPCTG5(JL)
          ZPCTG = - PLIGH_CTG5(JL) * PLIGH_TOT(JL) / ZPCTG5(JL)**2
          PLIGH_TOT(JL) = 0.0_JPRB

          IF ( ZCOLDDPT5(JL) < 14.0_JPRB ) THEN

            IF (ZPCTG15(JL) < 0.0_JPRB) ZPCTG = 0.0_JPRB

            ZFACT = - ZPCTG / ZFACT5(JL)**2

            ZCOLDDPT = ZCOLDDPT &
                       & + ( 0.021_JPRB*4.0_JPRB*(ZCOLDDPT5(JL)**3) & 
                       &  -  0.648_JPRB*3.0_JPRB*(ZCOLDDPT5(JL)**2) &
                       &  +  7.49_JPRB *2.0_JPRB* ZCOLDDPT5(JL)     &
                       &  -  36.54_JPRB ) * ZFACT 
          ENDIF

          IF (PCDEPTH5(JL) > 5.5_JPRB) THEN
            PCDEPTH(JL) = PCDEPTH(JL) + ZCOLDDPT
          ENDIF
          ZCOLDDPT = 0.0_JPRB

          ! Cloud-to-ground flash rate in flashes/min  -> convert to flashes/(day*km2).
          PLIGH_CTG(JL) = PLIGH_CTG(JL) * (1440.0_JPRB / ZAREA_REF)

          IF (ZLIGH_CTG15(JL) < 0.0_JPRB) PLIGH_CTG (JL) = 0.0_JPRB

          IF (LDLAND(JL)) THEN
            ZPREC_CV(JL) = ZPREC_CV(JL) + PLIGH_CTG(JL) &
                       & * ( -4.76E-2_JPRB + 5.41E-3_JPRB * 2.0_JPRB * ZPREC_CV5(JL) &
                       &    + 3.21E-4_JPRB * 3.0_JPRB * ZPREC_CV5(JL)**2 - 2.93E-6_JPRB * 4.0_JPRB * ZPREC_CV5(JL)**3 ) 
          ELSE
            ZPREC_CV(JL) = ZPREC_CV(JL) + PLIGH_CTG(JL) &
                       & * ( -4.80E-2_JPRB + 5.45E-3_JPRB * 2.0_JPRB * ZPREC_CV5(JL) &
                       &    + 3.68E-5_JPRB * 3.0_JPRB * ZPREC_CV5(JL)**2 - 2.42E-7_JPRB * 4.0_JPRB * ZPREC_CV5(JL)**3 )
          ENDIF
          PLIGH_CTG(JL) = 0.0_JPRB

        ENDIF
      ENDIF 

      IF ( NLIMODE == 8 ) THEN
        ! For Allen and Prickering (2002) param.
        ! Total convective surface precipitation (in mm/day; capped at 90 mm/day).
        IF ( ((PFPLCL5(JL,KLEV) + PFPLCN5(JL,KLEV)) * 86400.0_JPRB) < 90.0_JPRB) THEN
          PFPLCL(JL,KLEV) = PFPLCL(JL,KLEV) + ZPREC_CV(JL) * 86400.0_JPRB
          PFPLCN(JL,KLEV) = PFPLCN(JL,KLEV) + ZPREC_CV(JL) * 86400.0_JPRB
          ZPREC_CV(JL) = 0.0_JPRB
        ENDIF
      ENDIF

      IF ( NLIMODE == 6 ) THEN

        ILEVTOPG = MAX(IFREEZ25,KCTOP(JL))
        ILEVBOTG = MIN(IFREEZ,KCBOT(JL))

        ! Land/sea-dependent factor for the partitioning of frozen precipitation into graupel and snow.
        IF (LDLAND(JL)) THEN
          ZBETA = 0.70_JPRB
        ELSE
          ZBETA = 0.45_JPRB
        ENDIF

        ! Electric charge production rate.
        DO JK=ILEVBOTG,ILEVTOPG,-1

          ZQGRAUP = 0.0_JPRB
          ZQL2 = 0.0_JPRB
          ZQSNOW = 0.0_JPRB
          ZQGRAUP = 0.0_JPRB
          ZPFROZEN = 0.0_JPRB
          ZRHO = 0.0_JPRB

          ZQGRAUP       = ZQGRAUP       + ZCHARGE(JL) * ZQL25(JL,JK)    * (PAPH5(JL,JK)-PAPH5(JL,JK-1)) * Z1G
          ZQL2          = ZQL2          + ZCHARGE(JL) * ZQGRAUP5(JL,JK) * (PAPH5(JL,JK)-PAPH5(JL,JK-1)) * Z1G
          PAPH(JL,JK)   = PAPH(JL,JK)   + ZCHARGE(JL) * ZQGRAUP5(JL,JK) * ZQL25(JL,JK) * Z1G
          PAPH(JL,JK-1) = PAPH(JL,JK-1) - ZCHARGE(JL) * ZQGRAUP5(JL,JK) * ZQL25(JL,JK) * Z1G

          ! Fraction of frozen precipitation flux in the form of graupel inside this layer.

          IF (LLTEST1(JL,JK)) ZQL2 = 0.0_JPRB

          PLU(JL,JK) = PLU(JL,JK) + ZQL2
          ZQSNOW     = ZQSNOW     + ZQL2
!          ZQL2 = 0.0_JPRB
 
          ZPFROZEN = ZPFROZEN + ZQSNOW * (1.0_JPRB - ZBETA) / (ZRHO5(JL,JK) * 0.5_JPRB)
          ZRHO     = ZRHO     - ZQSNOW * (1.0_JPRB - ZBETA) * ZPFROZEN5(JL,JK) / (ZRHO5(JL,JK)**2 * 0.5_JPRB)
!          ZQSNOW = 0.0_JPRB
         
          ZPFROZEN = ZPFROZEN + ZQGRAUP * ZBETA / (ZRHO5(JL,JK) * 3.0_JPRB)
          ZRHO     = ZRHO     - ZQGRAUP * ZBETA * ZPFROZEN5(JL,JK) / (ZRHO5(JL,JK)**2 * 3.0_JPRB)
!          ZQGRAUP = 0.0_JPRB

          IF (PFPLCN5(JL,JK) > 0.0_JPRB) PFPLCN(JL,JK) = PFPLCN(JL,JK) + ZPFROZEN
!          ZPFROZEN = 0.0_JPRB

          PAP(JL,JK) = PAP(JL,JK) + ZRHO / (RD*PT5(JL,JK))
          PT(JL,JK)  = PT(JL,JK)  - ZRHO * PAP5(JL,JK) / (RD*PT5(JL,JK)**2)
!          ZRHO = 0.0_JPRB

        ENDDO

        ! Convective cloud depth.
        IF ( (PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,KCBOT(JL)))*ZGEO2KM > 0.0_JPRB ) THEN
          PAPHI(JL,KCTOP(JL)) = PAPHI(JL,KCTOP(JL)) + ZCDEPTH(JL) * ZGEO2KM
          PAPHI(JL,KCBOT(JL)) = PAPHI(JL,KCBOT(JL)) - ZCDEPTH(JL) * ZGEO2KM
          ZCDEPTH(JL) = 0.0_JPRB
        ENDIF     
        
        ! Convective cloud base height.
        IF ( (PAPHI5(JL,KCBOT(JL)) - PAPHI5(JL,KLEV))*ZGEO2KM > 0.0_JPRB ) THEN
          PAPHI(JL,KCBOT(JL)) = PAPHI(JL,KCBOT(JL)) + ZCBASEH(JL) * ZGEO2KM  
          PAPHI(JL,KLEV)      = PAPHI(JL,KLEV)      - ZCBASEH(JL) * ZGEO2KM  
          ZCBASEH(JL) = 0.0_JPRB
        ENDIF     

      ENDIF

      IF ( NLIMODE <= 3 ) THEN
        ! Total convective cloud ice.
        DO JK=KLEV,1,-1
          ZQL = PICE(JL) * (PAPH5(JL,JK) - PAPH5(JL,JK-1)) * Z1G
          PAPH(JL,JK)   = PAPH(JL,JK)   + PICE(JL) * ZQL5(JL,JK) * Z1G
          PAPH(JL,JK-1) = PAPH(JL,JK-1) - PICE(JL) * ZQL5(JL,JK) * Z1G
        
          IF (LLTEST2(JL,JK)) ZQL = 0.0_JPRB

          PLU(JL,JK) = PLU(JL,JK) + ZQL * (1.0_JPRB - ZALFA5(JL,JK))
          ZALFA = - ZQL * PLU5(JL,JK)

          PT (JL,JK) = PT (JL,JK) + FOEALFCUAD(ZALFA,PT5(JL,JK))
        ENDDO
      ENDIF

      ! Diagnose updraft velocity for lightning formulae.

      IF ( NLIMODE <= 3 .OR. NLIMODE == 7 ) THEN

        ZDEPTH = 0.0_JPRB

        IF (ZDEPTH5(JL) > 0.0_JPRB) THEN
          ZDEPTH = ZDEPTH - PWMFU(JL) * ZWMFU15(JL) / ZDEPTH5(JL)**2
          PWMFU(JL) = PWMFU(JL) / ZDEPTH5(JL)
        ELSE
          PWMFU(JL) = 0.0_JPRB
        ENDIF

        DO JK=KCBOT(JL),KCTOP(JL),-1
          IF (PMFU5(JL,JK) > 0.0_JPRB) THEN

            Z1RHO5 = 1.0_JPRB / ZRHO5(JL,JK)

            PMFU(JL,JK)    = PMFU(JL,JK)   + PWMFU(JL) * (PAPHI5(JL,JK-1)-PAPHI5(JL,JK)) * Z1RHO5
            PAPHI(JL,JK-1) = PAPHI(JL,JK-1) + PWMFU(JL) * PMFU5(JL,JK) * Z1RHO5
            PAPHI(JL,JK)   = PAPHI(JL,JK)   - PWMFU(JL) * PMFU5(JL,JK) * Z1RHO5
            ZRHO           =               - PWMFU(JL) * PMFU5(JL,JK) * (PAPHI5(JL,JK-1)-PAPHI5(JL,JK)) * Z1RHO5**2
            
            PAPHI(JL,JK-1) = PAPHI(JL,JK-1) + ZDEPTH 
            PAPHI(JL,JK)   = PAPHI(JL,JK)   - ZDEPTH 

            PAP(JL,JK) = PAP(JL,JK) + ZRHO / (RD*PT5(JL,JK)) 
            PT(JL,JK)  = PT(JL,JK)  - ZRHO * PAP5(JL,JK) / (RD*PT5(JL,JK)**2)

          ENDIF
        ENDDO

        ZDEPTH = 0.0_JPRB
        PWMFU(JL) = 0.0_JPRB

      ENDIF

      IF (LLTEST3(JL)) THEN
        PCTOPH(JL) = PCTOPH(JL) + PCDEPTH(JL) 
        PCDEPTH(JL) = 0.0_JPRB
      ENDIF

      ! Cold cloud depth
      IF ( (PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,IFREEZ))*ZGEO2KM > 0.0_JPRB ) THEN
        PAPHI(JL,KCTOP(JL)) = PAPHI(JL,KCTOP(JL)) + PCDEPTH(JL) * ZGEO2KM
        PAPHI(JL,IFREEZ)    = PAPHI(JL,IFREEZ)    - PCDEPTH(JL) * ZGEO2KM
        PCDEPTH(JL) = 0.0_JPRB
      ENDIF

      ! Total cloud depth
      IF ( (PAPHI5(JL,KCTOP(JL)) - PAPHI5(JL,KCBOT(JL)))*ZGEO2KM > 0.0_JPRB ) THEN
        PAPHI(JL,KCTOP(JL)) = PAPHI(JL,KCTOP(JL)) + PCTOPH(JL) * ZGEO2KM
        PAPHI(JL,KCBOT(JL)) = PAPHI(JL,KCBOT(JL)) - PCTOPH(JL) * ZGEO2KM
        PCTOPH(JL) = 0.0_JPRB
      ENDIF

    ENDIF

    DO JK=KCBOT(JL),KCTOP(JL),-1
      IF (LLTEST4(JL,JK)) THEN
        PFPLCL(JL,JK) = PFPLCL(JL,JK) + PPRECMX(JL)
        PFPLCN(JL,JK) = PFPLCN(JL,JK) + PPRECMX(JL)
        PPRECMX(JL) = 0.0_JPRB
      ENDIF
    ENDDO
      
  ENDIF

ENDDO

! Initializations
PCTOPH (:)=0.0_JPRB
PPRECMX (:)=0.0_JPRB
PICE (:)=0.0_JPRB
PCDEPTH (:)=0.0_JPRB
PWMFU (:)=0.0_JPRB

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CULIGHTAD',1,ZHOOK_HANDLE)

END SUBROUTINE CULIGHTAD
