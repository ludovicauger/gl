SUBROUTINE VDFBC(KIDIA,KFDIA,KLON,KTILES &
           &,PTVL   ,PTVH   ,PCVLC  ,PCVHC &
           &,PLSM   ,PCI    ,PGEMU  ,PSNM1M ,PAZ0M  ,PWLM1M &
           &,LDLAND ,LDSICE ,LDNH &
           &,KTVL   ,KTVH &
           &,PCVL   ,PCVH   ,PWLMX  ,PFRTI)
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

#include "tsmbkind.h"

USE YOESOIL  , ONLY : RQSNCR   ,RWLMAX   ,RCIMIN
USE YOEVEG   , ONLY : RVCOV    ,RVLAI


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLON
INTEGER_M :: KTILES



REAL_B ::    PTVL(KLON)   ,PTVH(KLON)   ,PCVLC(KLON)  ,PCVHC(KLON)&
       &,PLSM(KLON)   ,PCI(KLON) ,PGEMU(KLON)  ,PSNM1M(KLON)&
       &,PAZ0M(KLON)  ,PWLM1M(KLON)
LOGICAL LDLAND(KLON) ,LDSICE(KLON) ,LDNH(KLON)
INTEGER_M :: KTVL(KLON)   ,KTVH(KLON)
REAL_B ::    PCVL(KLON)   ,PCVH(KLON)   ,PWLMX(KLON),PFRTI(KLON,KTILES)

!     Local arrays

REAL_B ::    ZCVW(KLON)   ,ZCVS(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL


!         Convert types to integer

KTVL(KIDIA:KFDIA)=NINT(PTVL(KIDIA:KFDIA))
KTVH(KIDIA:KFDIA)=NINT(PTVH(KIDIA:KFDIA))

!         Correct fractions dependent on type

DO JL=KIDIA,KFDIA
  PCVL(JL)=PCVLC(JL)*RVCOV(KTVL(JL))
  PCVH(JL)=PCVHC(JL)*RVCOV(KTVH(JL))
ENDDO

!         Miscellaneous fields needed elsewhere

DO JL=KIDIA,KFDIA
  LDLAND(JL)=PLSM(JL) > _HALF_
  LDSICE(JL)=.NOT.LDLAND(JL).AND.PCI(JL) > RCIMIN
  LDNH(JL)=PGEMU(JL) > _ZERO_
  ZCVS(JL)=MIN(_ONE_,PSNM1M(JL)*RQSNCR)
  PWLMX(JL)=RWLMAX*(_ONE_-PCVL(JL)-PCVH(JL)&
   &+PCVL(JL)*RVLAI(KTVL(JL))&
   &+PCVH(JL)*RVLAI(KTVH(JL)))
  ZCVW(JL)=MIN(_ONE_,PWLM1M(JL)/PWLMX(JL))
ENDDO

!        Define surface fractions

PFRTI(KIDIA:KFDIA,1:KTILES)=_ZERO_
DO JL=KIDIA,KFDIA
  IF (.NOT. LDLAND(JL)) THEN
    IF (LDSICE(JL)) THEN
      PFRTI(JL,2)=MAX(RCIMIN,PCI(JL))
      PFRTI(JL,1)=_ONE_-PFRTI(JL,2)
    ELSE
      PFRTI(JL,1)=_ONE_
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

    PFRTI(JL,5)=ZCVS(JL)*(_ONE_-PCVH(JL))
    PFRTI(JL,7)=ZCVS(JL)*PCVH(JL)
    PFRTI(JL,3)=(_ONE_-ZCVS(JL))*ZCVW(JL)
    PFRTI(JL,4)=PCVL(JL)*(_ONE_-ZCVS(JL))*(_ONE_-ZCVW(JL))
    PFRTI(JL,6)=PCVH(JL)*(_ONE_-ZCVS(JL))*(_ONE_-ZCVW(JL))
    PFRTI(JL,8)=(_ONE_-PCVL(JL)-PCVH(JL))*(_ONE_-ZCVS(JL))*(_ONE_-ZCVW(JL))
  ENDIF
ENDDO

END SUBROUTINE VDFBC
