SUBROUTINE GPENDTR( &
 ! --- INPUT ------------------------------------------------------------------
 & CDCONF &
 &,KST,KEND,LDADNMI,PDT &
 &,PGFLT1  &
 &,PSLB2VDAUX1 &
 &,PUT0 ,PVT0  ,PTT0 ,PSPT0 &
 &,PSLB2USI,PSLB2VSI ,PSLB2TSI,PSLB2SPSI,PSLB2PDSI,PSLB2VDSI &
 ! --- OUTPUT -----------------------------------------------------------------
 &,PUT1    ,PVT1     ,PTT1     &
 &,PSPD1   ,PSVD1    ,PSVDAUX1,PSPT1 &
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 &,PGFL &
 ! - INPUT-TEST .
 &, CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA  
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : LSLAG    ,LSPRT    ,LNHDYN 
USE YOMCST   , ONLY : RD
USE YOECLDP  , ONLY : RAMIN    ,RLMIN    ,RCLDMAX
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       ,YL       ,YI

#ifdef DOC
!**** *GPENDTR - Final memory transfers in CPGLAG

!     Purpose.

!**   Interface.
!     ----------
!        *CALL* *GPENDTR(...)*

!        Explicit arguments : see CPGLAG, all names the same
!        -------------------- except for DOCTOR norm modifications

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*
!     --------

!     Modifications.
!     --------------
!      Original : 95-03-02 (From CPGLAG)
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 98-01-09 by E. Holm : changed order of ozone and 
!                                     included spectral switch
!      Modified 15-10-01 D.Salmond FULLIMP mods
!      Modified 30-09-02 P.Smolikova : variable d4 in NH
!      Modified 12-10-2002 by J. Masek: PC bugfix.
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      Modified 10-2002 K. YESSAD: cleanings for better vectorization.

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN)   :: KST
INTEGER_M,INTENT(IN)   :: KEND
LOGICAL,INTENT(IN)     :: LDADNMI
REAL_B,INTENT(IN)      :: PDT
REAL_B,INTENT(IN)      :: PGFLT1   (NPROMA,NFLEVG,YGFL%NDIM1)
REAL_B,INTENT(IN)      :: PSLB2VDAUX1(NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PUT0  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PVT0  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PTT0  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSPT0 (NPROMA)
REAL_B,INTENT(IN)      :: PSLB2USI (NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSLB2VSI (NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSLB2TSI (NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSLB2SPSI(NPROMA)
REAL_B,INTENT(IN)      :: PSLB2PDSI(NPROMA,NFLEVG)
REAL_B,INTENT(IN)      :: PSLB2VDSI(NPROMA,NFLEVG)
! * OUTPUT:
REAL_B,INTENT(OUT)     :: PUT1     (NPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PVT1     (NPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PTT1     (NPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSPD1    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSVD1    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSVDAUX1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT)     :: PSPT1    (NPROMA)
! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)     :: PGFL     (NPROMA,NFLEVG,YGFL%NDIM)
! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
!   --- ZR1,ZCP1,ZDUM useful when LSPRT=T only ---
REAL_B :: ZR1 (NPROMA,NFLEVG)
REAL_B :: ZCP1(NPROMA,NFLEVG)
REAL_B :: ZDUM(NPROMA,NFLEVG)
REAL_B :: ZR0 (NPROMA,NFLEVG)
REAL_B :: ZCP0(NPROMA,NFLEVG)

! * LOCAL REAL SCALARS:
REAL_B    :: ZLTOT,ZRD_R

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF,JGFL

!     ------------------------------------------------------------------

!*       1.  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)
!            ------------------------------------------------
IF(CDLOCK /= 'GPENDTR') CALL ABOR1('GPENDTR: BAD NUMBER OF ARGUMENTS!')

ZRD_R = _ONE_/RD
IF (.NOT.LDADNMI ) THEN

  PUT1(KST:KEND,1:NFLEVG)=PUT1(KST:KEND,1:NFLEVG)+PSLB2USI(KST:KEND,1:NFLEVG)
  PVT1(KST:KEND,1:NFLEVG)=PVT1(KST:KEND,1:NFLEVG)+PSLB2VSI(KST:KEND,1:NFLEVG)
  PTT1(KST:KEND,1:NFLEVG)=PTT1(KST:KEND,1:NFLEVG)+PSLB2TSI(KST:KEND,1:NFLEVG)
  IF(LNHDYN) THEN
    PSPD1(KST:KEND,1:NFLEVG)=PSPD1(KST:KEND,1:NFLEVG)+PSLB2PDSI(KST:KEND,1:NFLEVG)
    PSVD1(KST:KEND,1:NFLEVG)=PSVD1(KST:KEND,1:NFLEVG)+PSLB2VDSI(KST:KEND,1:NFLEVG)
    IF (NVDVAR == 4) PSVDAUX1(KST:KEND,1:NFLEVG)=PSLB2VDAUX1(KST:KEND,1:NFLEVG)
  ENDIF
  
  PSPT1(KST:KEND)=PSPT1(KST:KEND)+PSLB2SPSI(KST:KEND)
  
  IF (LSPRT) THEN
    CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFLT1(1,1,YQ%MP1), &
     &PGFLT1(1,1,YI%MP1),PGFLT1(1,1,YL%MP1),ZCP1,ZR1,ZDUM)
    PTT1(KST:KEND,1:NFLEVG)=ZR1(KST:KEND,1:NFLEVG)*PTT1(KST:KEND,1:NFLEVG)*ZRD_R
  ENDIF

!!$  DO JGFL=1,YGFL%NUMFLDS
!!$    IF(YGFLC(JGFL)%LT1) THEN
!!$      PGFL(KST:KEND,:,YGFLC(JGFL)%MP) = PGFLT1(KST:KEND,:,YGFLC(JGFL)%MP1)
!!$    ENDIF
!!$  ENDDO
  
  
ELSEIF (.NOT.LSPRT) THEN
  
!*       2.0  TRANSFER FROM BUFFER TO T+DT ARRAYS AND DIVIDE BY TIME-STEP
!            (NNMI WITH NOT SPECTRAL RT, TENDENCIES REQUESTED)

  PUT1(KST:KEND,1:NFLEVG)=PUT1(KST:KEND,1:NFLEVG)/PDT
  PVT1(KST:KEND,1:NFLEVG)=PVT1(KST:KEND,1:NFLEVG)/PDT
  PTT1(KST:KEND,1:NFLEVG)=PTT1(KST:KEND,1:NFLEVG)/PDT
  IF(LNHDYN) THEN
    PSPD1(KST:KEND,1:NFLEVG)=_ZERO_
    PSVD1(KST:KEND,1:NFLEVG)=_ZERO_
    IF (NVDVAR == 4) PSVDAUX1(KST:KEND,1:NFLEVG)=_ZERO_
  ENDIF
  PSPT1(KST:KEND)=PSPT1(KST:KEND)/PDT

ELSE

!*       3.0  TRANSFER FROM BUFFERS TO T+DT ARRAYS
!            (NNMI WITH  SPECTRAL RT, TENDENCIES REQUESTED)

  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFLT1(1,1,YQ%MP1), &
   &PGFLT1(1,1,YI%MP1),PGFLT1(1,1,YL%MP1),ZCP1,ZR1,ZDUM)
  CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PGFL(1,1,YQ%MP), &
   &PGFL(1,1,YI%MP),PGFL(1,1,YL%MP),ZCP0,ZR0,ZDUM)

  PUT1(KST:KEND,1:NFLEVG)= (PUT1(KST:KEND,1:NFLEVG)-PUT0(KST:KEND,1:NFLEVG))/PDT
  PVT1(KST:KEND,1:NFLEVG)= (PVT1(KST:KEND,1:NFLEVG)-PVT0(KST:KEND,1:NFLEVG))/PDT
  PTT1(KST:KEND,1:NFLEVG)=(ZR1(KST:KEND,1:NFLEVG)*PTT1(KST:KEND,1:NFLEVG)/RD &
     &-ZR0(KST:KEND,1:NFLEVG)*PTT0(KST:KEND,1:NFLEVG)/RD)/PDT
  IF(LNHDYN) THEN
    PSPD1(KST:KEND,1:NFLEVG) = _ZERO_
    PSVD1(KST:KEND,1:NFLEVG) = _ZERO_
    IF (NVDVAR == 4) PSVDAUX1(KST:KEND,1:NFLEVG)=_ZERO_
  ENDIF

  PSPT1(KST:KEND) = (PSPT1(KST:KEND)-PSPT0(KST:KEND))/PDT

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPENDTR
