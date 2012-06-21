SUBROUTINE VDFBC(KIDIA,KFDIA,KLON,KTILES,&
 & PTVL   ,PTVH   ,PCVLC  ,PCVHC,&
 & PLSM   ,PCI    ,PGEMU  ,PSNM1M ,PAZ0M  ,PWLM1M,&
 & LDLAND ,LDSICE ,LDNH,&
 & KTVL   ,KTVH,&
 & PCVL   ,PCVH   ,PWLMX  ,PFRTI)  
!     ------------------------------------------------------------------

!**   *VDFBC* - CREATES BOUNDARY CONDITIONS CHARACTERIZING THE SURFACE

!     P. VITERBO       E.C.M.W.F.         18-02-99

!     PURPOSE
!     -------

!     CREATES AUXILIARY FIELDS NEEDED BY VDFMAIN, SRFMAIN, AND RADSRF

!     INTERFACE
!     ---------

!     *VDFBC* IS CALLED BY *CALLPAR* AND *RADPAR*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KTILES*       TILE INDEX
!     *PTVL*         LOW VEGETATION TYPE (REAL)
!     *PTVH*         HIGH VEGETATION TYPE (REAL)

!     INPUT PARAMETERS (REAL):

!     *PCVLC*        LOW VEGETATION COVER  (CLIMATE)                (0-1)
!     *PCVHC*        HIGH VEGETATION COVER (CLIMATE)                (0-1)
!     *PLSM*         LAND-SEA MASK                                  (0-1)
!     *PCI*          SEA-ICE FRACTION                               (0-1)
!     *PGEMU*        COSINE OF LATITUDE
!     *PSNM1M*       SNOW DEPTH (LIQUID WATER EQUIVALENT)           M
!     *PAZ0M*        MOMENTUM ROUGHNESS LENGTH                      M
!     *PWLM1M*       INTERCEPTION RESERVOIR CONTENTS                M

!     OUTPUT PARAMETERS (LOGICAL):

!     *LDLAND*       LAND INDICATOR
!     *LDSICE*       SEA-ICE INDICATOR
!     *LDNH*         NORTHERN HEMISPHERE INDICATOR

!     OUTPUT PARAMETERS (REAL):

!     *PCVL*         LOW VEGETATION COVER  (CORRECTED)              (0-1)
!     *PCVH*         HIGH VEGETATION COVER (CORRECTED)              (0-1)
!     *PWLMX*        MAXIMUM SKIN RESERVOIR CAPACITY                M
!     *PFRTI*        TILE FRACTIONS                                 (0-1)
!            1 : WATER                  5 : SNOW ON LOW-VEG+BARE-SOIL
!            2 : ICE                    6 : DRY SNOW-FREE HIGH-VEG
!            3 : WET SKIN               7 : SNOW UNDER HIGH-VEG
!            4 : DRY SNOW-FREE LOW-VEG  8 : BARE SOIL

!     OUTPUT PARAMETERS (INTEGER):

!     *KTVL*         LOW VEGETATION COVER
!     *KTVH*         HIGH VEGETATION COVER

!     METHOD
!     ------

!     IT IS NOT ROCKET SCIENCE, BUT CHECK DOCUMENTATION

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOESOIL  , ONLY : RQSNCR   ,RWLMAX   ,RCIMIN
USE YOEVEG   , ONLY : RVCOV    ,RVLAI

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTVL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTVH(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVLC(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCVHC(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSNM1M(KLON) 
REAL(KIND=JPRB)                  :: PAZ0M(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWLM1M(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDLAND(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDSICE(KLON) 
LOGICAL           ,INTENT(OUT)   :: LDNH(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KTVL(KLON) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KTVH(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCVL(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCVH(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWLMX(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTI(KLON,KTILES) 

REAL(KIND=JPRB) ::    ZCVW(KLON)   ,ZCVS(KLON)

INTEGER(KIND=JPIM) :: JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!         Convert types to integer

IF (LHOOK) CALL DR_HOOK('VDFBC',0,ZHOOK_HANDLE)
KTVL(KIDIA:KFDIA)=NINT(PTVL(KIDIA:KFDIA))
KTVH(KIDIA:KFDIA)=NINT(PTVH(KIDIA:KFDIA))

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

PFRTI(KIDIA:KFDIA,1:KTILES)=0.0_JPRB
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
IF (LHOOK) CALL DR_HOOK('VDFBC',1,ZHOOK_HANDLE)

END SUBROUTINE VDFBC
