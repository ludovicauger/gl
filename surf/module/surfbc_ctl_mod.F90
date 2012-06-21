MODULE SURFBC_CTL_MOD
CONTAINS
SUBROUTINE SURFBC_CTL(KIDIA,KFDIA,KLON,KTILES,&
 & PTVL   ,PTVH   ,PSOTY  ,PCVLC  ,PCVHC,&
 & PLSM   ,PCI    ,PGEMU  ,PSNM1M ,PWLM1M,&
 & LDLAND ,LDSICE ,LDNH,&
 & KTVL   ,KTVH   ,KSOTY,&
 & PCVL   ,PCVH   ,PWLMX  ,PFRTI)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOS_SOIL  , ONLY : RQSNCR   ,RWLMAX   ,RCIMIN ,RTHRFRTI
USE YOS_VEG   , ONLY : RVCOV    ,RVLAI

#ifdef DOC
!     ------------------------------------------------------------------
!**   *SURFBC* - CREATES BOUNDARY CONDITIONS CHARACTERIZING THE SURFACE

!     PURPOSE
!     -------
!     CREATES AUXILIARY FIELDS NEEDED BY SURFEXCDRIVER, SURFTSTP, AND SURFRAD

!     INTERFACE
!     ---------
!     *SURFBC* IS CALLED BY *CALLPAR* AND *RADPAR*

!     INPUT PARAMETERS (INTEGER):
!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KTILES*       TILE INDEX
!     *PTVL*         LOW VEGETATION TYPE (REAL)
!     *PTVH*         HIGH VEGETATION TYPE (REAL)
!     *PSOTY*        SOIL TYPE (REAL)                               (1-6)

!     INPUT PARAMETERS (REAL):
!     *PCVLC*        LOW VEGETATION COVER  (CLIMATE)                (0-1)
!     *PCVHC*        HIGH VEGETATION COVER (CLIMATE)                (0-1)
!     *PLSM*         LAND-SEA MASK                                  (0-1)
!     *PCI*          SEA-ICE FRACTION                               (0-1)
!     *PGEMU*        COSINE OF LATITUDE
!     *PSNM1M*       SNOW MASS (per unit area)                      kg/m**2
!     *PWLM1M*       INTERCEPTION RESERVOIR CONTENTS                kg/m**2

!     OUTPUT PARAMETERS (LOGICAL):
!     *LDLAND*       LAND INDICATOR
!     *LDSICE*       SEA-ICE INDICATOR
!     *LDNH*         NORTHERN HEMISPHERE INDICATOR

!     OUTPUT PARAMETERS (REAL):
!     *PCVL*         LOW VEGETATION COVER  (CORRECTED)              (0-1)
!     *PCVH*         HIGH VEGETATION COVER (CORRECTED)              (0-1)
!     *PWLMX*        MAXIMUM SKIN RESERVOIR CAPACITY                kg/m**2
!     *PFRTI*        TILE FRACTIONS                                 (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL

!     OUTPUT PARAMETERS (INTEGER):
!     *KTVL*         LOW VEGETATION COVER
!     *KTVH*         HIGH VEGETATION COVER
!     *PSOTY*        SOIL TYPE                                      (1-6)

!     METHOD
!     ------
!     IT IS NOT ROCKET SCIENCE, BUT CHECK DOCUMENTATION

!     Modifications
!     P. VITERBO       E.C.M.W.F.         18-02-99
!     J.F. Estrade *ECMWF* 03-10-01 move in surf vob
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     P. Viterbo    24-05-2004      Change surface units
!     P. Viterbo   ECMWF   03-12-2004  Include user-defined RTHRFRTI
!     G. Balsamo   ECMWF   15-01-2007  Add soil type
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! Declaration of arguments

INTEGER(KIND=JPIM), INTENT(IN)  :: KIDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM), INTENT(IN)  :: KLON
INTEGER(KIND=JPIM), INTENT(IN)  :: KTILES

REAL(KIND=JPRB),    INTENT(IN)  :: PTVL(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PTVH(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PSOTY(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PCVLC(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PCVHC(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PLSM(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PCI(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PGEMU(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PSNM1M(:)
REAL(KIND=JPRB),    INTENT(IN)  :: PWLM1M(:)

LOGICAL,   INTENT(OUT) :: LDLAND(:)
LOGICAL,   INTENT(OUT) :: LDSICE(:)
LOGICAL,   INTENT(OUT) :: LDNH(:)

INTEGER(KIND=JPIM), INTENT(OUT) :: KTVL(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KTVH(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KSOTY(:)

REAL(KIND=JPRB),    INTENT(OUT) :: PCVL(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PCVH(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PWLMX(:)
REAL(KIND=JPRB),    INTENT(OUT) :: PFRTI(:,:)


REAL(KIND=JPRB) ::    ZCVW(KLON)   ,ZCVS(KLON) ,ZFRAUX(KLON)

INTEGER(KIND=JPIM) :: JL,JT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!         Convert types to integer

IF (LHOOK) CALL DR_HOOK('SURFBC_CTL_MOD:SURFBC_CTL',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  KTVL(JL)=NINT(PTVL(JL))
  KTVH(JL)=NINT(PTVH(JL))
  KSOTY(JL)=NINT(PSOTY(JL))
ENDDO

!         Correct fractions dependent on type

DO JL=KIDIA,KFDIA
  PCVL(JL)=PCVLC(JL)*RVCOV(KTVL(JL))
  PCVH(JL)=PCVHC(JL)*RVCOV(KTVH(JL))
ENDDO

!         Miscellaneous fields needed elsewhere
DO JL=KIDIA,KFDIA
  LDLAND(JL)=PLSM(JL) > 0.5_JPRB
  LDSICE(JL)=.NOT.LDLAND(JL).AND.PCI(JL) > RCIMIN
  LDNH(JL)=PGEMU(JL) > 0.0_JPRB
  ZCVS(JL)=MIN(1.0_JPRB,PSNM1M(JL)*RQSNCR)
  PWLMX(JL)=RWLMAX*(1.0_JPRB-PCVL(JL)-PCVH(JL)&
   & +PCVL(JL)*RVLAI(KTVL(JL))&
   & +PCVH(JL)*RVLAI(KTVH(JL)))  
  ZCVW(JL)=MIN(1.0_JPRB,PWLM1M(JL)/PWLMX(JL))
ENDDO

!        Define surface fractions
DO JT=1,KTILES
  DO JL=KIDIA,KFDIA
    PFRTI(JL,JT)=0.0_JPRB
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  IF (.NOT. LDLAND(JL)) THEN
    IF (LDSICE(JL)) THEN
      PFRTI(JL,2)=MAX(RCIMIN,PCI(JL))
      PFRTI(JL,1)=1.0_JPRB-PFRTI(JL,2)
    ELSE
      PFRTI(JL,1)=1.0_JPRB
    ENDIF
  ELSE

!         DEFINITION OF FRACTIONS:
!          3 climate fractions: Fraction of low veg. : ZCVL
!                               Fraction of High veg.: ZCVH
!                               Fraction of bare soil: 1-ZCVL-ZCVH
!          These fractions are subdivided by diagnostic fractions:
!                               Fraction of snow     : ZCVS
!                               Fraction of wet area : ZCVW*(1.-ZCVS)
!                               Fraction of dry area : (1.-ZCVW)*(1.-ZCVS)
!          Some of the 9 fractions are combined:
!                               area 3 : all 3 wet fractions
!                               area 4 : dry low vegetation only
!                               area 5 : snow on low veg. + snow on bare soil
!                               area 6 : dry high vegetation only
!                               area 7 : snow under high vegetation only
!                               area 8 : dry bare soil only
!          For the moment ice or water can not occur together 
!          with land cover. 

    PFRTI(JL,5)=ZCVS(JL)*(1.0_JPRB-PCVH(JL))
    PFRTI(JL,7)=ZCVS(JL)*PCVH(JL)
    PFRTI(JL,3)=(1.0_JPRB-ZCVS(JL))*ZCVW(JL)
    PFRTI(JL,4)=PCVL(JL)*(1.0_JPRB-ZCVS(JL))*(1.0_JPRB-ZCVW(JL))
    PFRTI(JL,6)=PCVH(JL)*(1.0_JPRB-ZCVS(JL))*(1.0_JPRB-ZCVW(JL))
    PFRTI(JL,8)=(1.0_JPRB-PCVL(JL)-PCVH(JL))*(1.0_JPRB-ZCVS(JL))*(1.0_JPRB-ZCVW(JL))
  ENDIF
ENDDO

! FRACTIONS OF TILES ABOVE A THRESHOLD, NORMALIZED TO SUM 1

IF (RTHRFRTI > 0._JPRB) THEN
  ZFRAUX(KIDIA:KFDIA)=0._JPRB

  DO JT=1,KTILES
    DO JL=KIDIA,KFDIA
      IF (PFRTI(JL,JT) < RTHRFRTI) THEN
        PFRTI(JL,JT)=0._JPRB
      ENDIF
      ZFRAUX(JL)=ZFRAUX(JL)+PFRTI(JL,JT)
    ENDDO
  ENDDO
  DO JT=1,KTILES
    DO JL=KIDIA,KFDIA
      PFRTI(JL,JT)=PFRTI(JL,JT)/ZFRAUX(JL)
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('SURFBC_CTL_MOD:SURFBC_CTL',1,ZHOOK_HANDLE)

END SUBROUTINE SURFBC_CTL
END MODULE SURFBC_CTL_MOD
