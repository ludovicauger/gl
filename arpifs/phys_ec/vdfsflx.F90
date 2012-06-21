!OPTIONS XOPT(HSFUN)
SUBROUTINE VDFSFLX(KIDIA,KFDIA,KLON,KLEV,PTMST,&
                   &PUM1,PVM1,PTM1,PQM1,PAPHM1,&
                   &PCPTGZ,PCPTS,PQS,PCFM,PCFH,PCFQ,PCAIR,PCSAT,&
                   &PKMFL,PKHFL,PKQFL)
!     ------------------------------------------------------------------

!**   *VDFSFLX* - COMPUTES SURFACE FLUXES


!     Original   A.C.M. BELJAARS       E.C.M.W.F.    24-02-91
!     Modified   A.C.M. BELJAARS  26-03-99  Tiling of the land surface

!     PURPOSE
!     -------

!     COMPUTE SURFACE FLUXES FOR LATER USE IN SIMILARITY FUNCTIONS

!     INTERFACE
!     ---------

!     *VDFSFLX* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF POINTS IN PACKET


!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMEPRATURE AT T-1
!     *PQM1*         SPECIFIC HUMIDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PCPTGZ*       DRY STATIC ENERGY AT T-1
!     *PCPTS*        DRY STATIC ENERGY AT SURFACE
!     *PQS*          SPECIFIC HUMIDITY AT SURFACE
!     *PQM1*         SPECIFIC HUMIDITY AT T-1
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)
!     *PCFQ*         PROP. TO EXCH. COEFF. FOR MOISTURE (C-STAR IN DOC.)
!                    (SURFACE LAYER ONLY)
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION


!     OUTPUT PARAMETERS (REAL):

!     *PKMFL*        KINEMATIC MOMENTUM FLUX (DOWN=POS.)
!     *PKHFL*        KINEMATIC HEAT FLUX     (DOWN=POS.)
!     *PKQFL*        KINEMATIC MOISTURE FLUX (DOWN=POS.)


!     METHOD
!     ------

!     MULTIPLY DIFFERENCES BETWEEN SURFACE AND MODEL VARIABLES AT
!     THE LOWEST MODEL LEVEL WITH THE RESPECTIVE EXCHANGE COEFFICIENTS.

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
USE YOETHF   , ONLY : RVTMP2
USE YOEVDF   , ONLY : RVDIFTS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON

!     DUMMY REAL SCALARS
REAL_B :: PTMST

REAL_B ::    PUM1(KLON,KLEV)  ,PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,&
        &PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1),PCPTGZ(KLON,KLEV),&
        &PCPTS(KLON)      ,PQS(KLON)          ,PCFM(KLON)       ,&
        &PCFH(KLON)       ,PCFQ(KLON)         ,&
        &PCAIR(KLON)      ,PCSAT(KLON)
REAL_B ::    PKMFL(KLON)      ,PKHFL(KLON)        ,PKQFL(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     LOCAL REAL SCALARS
REAL_B :: ZCDRO, ZCONS1, ZCONS16, ZKHFL


!*    LOCAL STORAGE
!     ----- -------




!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


ZCONS1 =RD/(RG*PTMST*RVDIFTS)
ZCONS16=RCPD*RVTMP2


!     ------------------------------------------------------------------

!        2. COMPUTE DENSITY AND SURFACE FLUXES AT T-1
!           ------- ------- --- ------- ------ -- ---

DO JL=KIDIA,KFDIA
  ZCDRO    =ZCONS1*PTM1(JL,KLEV)*(_ONE_+RETV*PQM1(JL,KLEV))/PAPHM1(JL,KLEV+1)
  PKMFL(JL)=ZCDRO*PCFM(JL)*SQRT(PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2)
  ZKHFL    =ZCDRO*PCFH(JL)*(PCPTGZ(JL,KLEV)-PCPTS(JL))
  PKQFL(JL)=ZCDRO*PCFQ(JL)*(PCAIR(JL)*PQM1(JL,KLEV)-PCSAT(JL)*PQS(JL))

  PKHFL(JL)=(ZKHFL-ZCONS16*PTM1(JL,KLEV)*PKQFL(JL))&
   &/(RCPD*(_ONE_+RVTMP2*PQM1(JL,KLEV)))

ENDDO


RETURN
END SUBROUTINE VDFSFLX
