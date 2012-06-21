SUBROUTINE SUEOROG(PSPOR)

!**** *SUEOROG*  - Routine to initialize the grid-point orography fields.

!     Purpose.
!     --------
!           Initialize the grid-point orography fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUEOROG(.....)*

!        Explicit arguments :
!        --------------------
!               PSPOR  - spectral orography field

!        Implicit arguments :
!        --------------------
!                 none
!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        
!       EINV_TRANS, EDIR_TRANS of transpack 
!        
!        
!        

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation


!     Author.
!     -------
!        V. Ducrocq   *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-16
!        R. Bubnova : 95-02-06 Second Orography Derivatives
!        C. Fischer : 98-01-07 Change size of ZGPOR(M) if LMESSP
!      R. El Khatib : 98-04-28 Reorganisation
!      G. Radnoti   : 01-03-11 transpack + remove LMESSP
!      A. Bogatchev : 03-04-14 Initializing IVSETSC and introducing it in 
!                              icalling sequence of  EINV_TRANS, EDIR_TRANS 
!                              after G.R.  
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2 
USE YOMCT0   , ONLY : LNHDYN   ,NPRTRV   
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : OROG     ,OROGL    ,OROGM    ,OROGLL   ,&
            &OROGMM   ,OROGLM
USE YOMMP    , ONLY : MYSETV


IMPLICIT NONE


REAL_B, INTENT(IN) :: PSPOR(NSPEC2)
REAL_B :: ZSPOR(1,NSPEC2)
REAL_B :: ZRMOUT(NGPTOT,3,1)
REAL_B :: ZSPOR2(2,NSPEC2)
REAL_B :: ZRMIN2(NGPTOT,2,1)
REAL_B :: ZRMOUT2(NGPTOT,6,1)

INTEGER_M :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER_M :: INUMLF(NPRTRV),IVSETSC(2)
INTEGER_M :: JROCB

INTERFACE
#include "einv_trans.h"
#include "edir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------



!*       1.1    INITIALIZE GRIDPOINT OROGRAPHY.
!               -------------------------------

ZSPOR (1,1:NSPEC2)=PSPOR(1:NSPEC2)
ZRMOUT=_ZERO_
IVSETSC(1)=NPRTRV
ILF=0
IF (MYSETV == NPRTRV) THEN
  ILF=1
ENDIF
ISTG=2
IGF=ISTG-1
CALL EINV_TRANS(PSPSCALAR=ZSPOR(1:ILF,:),PGP=ZRMOUT,LDSCDERS=.TRUE.,KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF))
OROG(1:NGPTOT)=ZRMOUT(1:NGPTOT,1,1)
OROGM(1:NGPTOT)=ZRMOUT(1:NGPTOT,2,1)
OROGL(1:NGPTOT)=ZRMOUT(1:NGPTOT,3,1)
IF (LNHDYN) THEN
    ZRMIN2(1:NGPTOT,1,1)=OROGM(1:NGPTOT)
    ZRMIN2(1:NGPTOT,2,1)=OROGL(1:NGPTOT)
    ZSPOR2=_ZERO_
    IFLDPP=2/NPRTRV
    IREST=2-IFLDPP*NPRTRV
    DO JROCB=1,NPRTRV
	IF( JROCB <= IREST )THEN
	INUMLF(JROCB)=IFLDPP+1
	ELSE
	INUMLF(JROCB)=IFLDPP
	ENDIF
    ENDDO
    ILF = INUMLF(MYSETV)
    ISTG = 1
    DO JROCB=1,NPRTRV
	IVSETSC(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
	ISTG = ISTG+INUMLF(JROCB)
    ENDDO
    IGF=ISTG-1
    CALL EDIR_TRANS(PSPSCALAR=ZSPOR2(1:ILF,:),PGP=ZRMIN2,KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF))
    ZRMOUT2=_ZERO_
    CALL EINV_TRANS(PSPSCALAR=ZSPOR2(1:ILF,:),PGP=ZRMOUT2,KPROMA=NGPTOT,LDSCDERS=.TRUE.,KVSETSC=IVSETSC(1:IGF))
    OROGMM(1:NGPTOT)=ZRMOUT2(1:NGPTOT,3,1)
    OROGLM(1:NGPTOT)=ZRMOUT2(1:NGPTOT,4,1)
    OROGLL(1:NGPTOT)=ZRMOUT2(1:NGPTOT,6,1) 
ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEOROG
