SUBROUTINE CPG2LGAD(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KSLB2,KASLB1,&
     &PB1,PB2,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,POROG,&
     &PGNORDL,PGNORDM,PCOLON,PSILON,PRINDX,PRINDY,&
     &PUT1,PVT1,PSPT1)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,NPROMA
USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LMESSP
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NBFPSL1  ,NBFPSL2  ,&
            &NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NSLWIDE  ,NSLB1    ,&
            &NSLB2    ,NFLDSLB1 ,NFLDSLB2 ,NSLB1EV  ,NSLB2EV  ,&
            &NSLBCT
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2SP1 ,&
            &MSLB2URL ,MSLB2VRL ,MSLB2URL5,MSLB2VRL5,&
            &MSLB2USI ,MSLB2VSI ,MSLB2USI5,MSLB2VSI5,&
            &MSLB2U15 ,MSLB2V15
USE PTRSLB1  , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1U0  ,MSLB1V0  ,&
            &MSLB1SP0 ,MSLB1U9  ,MSLB1V9  ,MSLB1SP9 ,MSLB1UR05,&
            &MSLB1VR05,MSLB1U05 ,MSLB1V05 ,MSLB1SP05,MSLB1U95 ,&
            &MSLB1V95 ,MSLB1SP95

#ifdef DOC
!**** *CPG2LGAD* - Grid point calculations 2D lagged part .(ADJ.)

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part (adjoint).

!**   Interface.
!     ----------
!        *CALL* *CPG2LGAD(...)*

!        Explicit arguments :
!        --------------------
!        ASSOCIATED WITH INPUT IN CPG2LAG:
!         CDCONF    : configuration of work (currently useless).          (I)
!         KGL1,KGL2 : first and last latitude of computations.            (I)
!         KNUMB     : number of elements of arrays for which computations (I)
!                     are performed (used in message passing version).
!         KSTGLO    : global offset (used in message passing version).    (I)
!         KASLB1    : horizontal dimension for semi-Lagrangian buffer.    (I)
!         PB1       : buffer for quantities to be interpolated.
!         PB2       : buffer for quantities at the arrival grid-point.    (O)
!         PGM       : mapping factor.                                     (I)
!         PGEMU     : sinus of the grid-point geographical latitude.
!         PGSQM2    : cosinus of the grid-point geographical latitude.
!         PGECLO    : cosinus of the grid-point geographical longitude.
!         PGESLO    : sinus of the grid-point geographical longitude.
!         POROG     : orography.
!         PGNORDL   : zonal component of the normalized vector directed
!                     towards the geographical north pole.
!         PGNORDM   : meridian component of the normalized vector directed
!                     towards the geographical north pole.
!         PCOLON    : cosinus of the grid-point longitude on the
!                     computational sphere.
!         PSILON    : sinus of the grid-point longitude on the
!                     computational sphere.
!         PRINDX    : x coordinate on the plane.
!         PRINDY    : y coordinate on the plane.

!        ASSOCIATED WITH OUTPUT IN CPG2LAG:
!         PUT1      : t+dt U-wind.                                        (IO)
!         PVT1      : t+dt V-wind.                                        (IO)
!         PSPT1     : t+dt equivalent height.                             (IO)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Is called by SCAN2MAD.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        J.N. Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-01
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!      Modified 98-08-05 by K. YESSAD: cleanings according to the CPG2LAG ones.
!      Modified 98-12-29 by C.Temperton (Adjoint of semi-Lagrangian)
!      Modified 99-03-15 by C.Temperton (Bugfixes for LMESSP=.T.)
!      Modified 99-06-23 by C.Temperton (L2TLFF option added)
!      Modified 99-11-19 by C.Temperton (bugfix, NSLB2 -> KSLB2)
!      Modified 00-03-06 by C.Temperton: Repairs following optimization
!                                        of 3-D semi-Lagrangian adjoint.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MDONEBUF
INTEGER_M, EXTERNAL :: MFINDBUF
INTEGER_M, EXTERNAL :: MGETBUF




!     ASSOCIATED WITH INPUT IN CPG2LAG:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KGL1
INTEGER_M,INTENT(IN) ::  KGL2
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2
INTEGER_M,INTENT(IN) ::  KASLB1
REAL_B,INTENT(IN) ::  PB1  (KASLB1,NFLDSLB1,NSLB1)
REAL_B,INTENT(INOUT) ::  PB2  (NPROMA,NFLDSLB2,KSLB2)
REAL_B,INTENT(IN) ::  PGM  (NPROMA)
REAL_B,INTENT(IN) ::  PGEMU  (NPROMA)
REAL_B,INTENT(IN) ::  PGSQM2 (NPROMA)
REAL_B,INTENT(IN) ::  PGECLO (NPROMA)
REAL_B,INTENT(IN) ::  PGESLO (NPROMA)
REAL_B,INTENT(IN) ::  POROG  (NPROMA)
REAL_B,INTENT(IN) ::  PGNORDL(NPROMA)
REAL_B,INTENT(IN) ::  PGNORDM(NPROMA)
REAL_B,INTENT(IN) ::  PCOLON (NPROMA)
REAL_B,INTENT(IN) ::  PSILON (NPROMA)
REAL_B,INTENT(IN) ::  PRINDX (NPROMA)
REAL_B,INTENT(IN) ::  PRINDY (NPROMA)

!     ASSOCIATED WITH OUTPUT IN CPG2LAG:
REAL_B,INTENT(INOUT) ::  PUT1(NPROMA)
REAL_B,INTENT(INOUT) ::  PVT1(NPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(NPROMA)

!     LOCAL:
INTEGER_M :: IBUFP1(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB1, IB2, IDONE, IEND, IFLDX, IGLEN, IGLST,&
             &IPCT, IPCTR, IST, IUSE, JGL, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB

!*       1.    PRELIMINARY COMPUTATIONS.
!              -------------------------

!*       1.1   COMPUTE "IST", "IEND"

IF (LMESSP) THEN
  IST   = 1
  IEND  = KNUMB
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
ENDIF

!*       1.2   COMPUTE "IB1" AND "IB2".
!              SET "PB2" TO ZERO

IF (LMESSP) THEN
  IB2=(KSTGLO-1)/NPROMA+1
ELSE
  IPCT=NLATPBF(KGL1)
  IF (LSLAG) THEN
    IB2=MFINDBUF(IPCT,NBFPSL2,NSLB2)
    LLNEWB=.FALSE.
  ELSE
    IUSE=NSLBCT(6,IPCT)
    IB2 =MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
  ENDIF
  IF(LLNEWB) THEN
    PB2(:,:,IB2)=_ZERO_
  ENDIF
ENDIF


IF (LSLAG) THEN
  IF (LMESSP) THEN
    IB1=1
  ELSE
    IPCT=NLATPBF(KGL1)
    IB1 = MFINDBUF(IPCT,NBFPSL1,NSLB1)
  ENDIF
ENDIF

!*       1.3   BUFFER POINTER

IF(LSLAG.AND.(.NOT.LMESSP)) THEN
  DO JGL=NDGSAG,NDGENG
    IBUFP1(JGL)=0
  ENDDO
  IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSAG,NDGUN))
  IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGENG,NDGUX))
  DO JGL = IGLST,IGLEN
    IPCTR=NLATPBF(JGL)
    IBUFP1(JGL)=MFINDBUF(IPCTR,NBFPSL1,NSLB1)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.   LAGGED PART OF GRIDPOINT COMPUTATIONS
!             -------------------------------------

!*       2.4  DIVIDE BY MAP FACTOR

DO JROF=IST,IEND
  PUT1(JROF)=PUT1(JROF)/PGM(JROF)
  PVT1(JROF)=PVT1(JROF)/PGM(JROF)
ENDDO

!*       2.2  COMMON PART FOR LAGGED EUL AND SL CALCULATIONS.

DO JROF=IST,IEND
  PB2(JROF,MSLB2U1,IB2)=PB2(JROF,MSLB2U1,IB2)+PUT1(JROF)
  PB2(JROF,MSLB2V1,IB2)=PB2(JROF,MSLB2V1,IB2)+PVT1(JROF)
  PB2(JROF,MSLB2SP1,IB2)=PB2(JROF,MSLB2SP1,IB2)+PSPT1(JROF)
ENDDO

!*       2.1  LAGGED SEMI-LAGRANGIAN CALCULATIONS

IF(LSLAG) THEN

  IFLDX=NFLDSLB1
  CALL LADINEAD(IST,IEND,KASLB1,NPROMA,1,IFLDX,NSLB1,IBUFP1 &
   &,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO &
   &,PGNORDL,PGNORDM,PRINDX,PRINDY,PB1 &
   &,PB1(1,MSLB1UR0,1),PB1(1,MSLB1VR0,1)&
   &,PB2(1,MSLB2URL,IB2)  ,PB2(1,MSLB2VRL,IB2)&
   &,PB1(1,MSLB1U0,1) ,PB1(1,MSLB1V0,1),PB1(1,MSLB1SP0,1)&
   &,PB1(1,MSLB1U9,1) ,PB1(1,MSLB1V9,1),PB1(1,MSLB1SP9,1)&
   &,PB1(1,MSLB1UR05,1),PB1(1,MSLB1VR05,1)&
   &,PB2(1,MSLB2URL5,IB2)  ,PB2(1,MSLB2VRL5,IB2)&
   &,PB1(1,MSLB1U05,1) ,PB1(1,MSLB1V05,1),PB1(1,MSLB1SP05,1)&
   &,PB1(1,MSLB1U95,1) ,PB1(1,MSLB1V95,1),PB1(1,MSLB1SP95,1)&
   &,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)&
   &,PB2(1,MSLB2USI5,IB2),PB2(1,MSLB2VSI5,IB2)&
   &,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)&
   &,PB2(1,MSLB2SP1,IB2)&
   &,PB2(1,MSLB2U15,IB2),PB2(1,MSLB2V15,IB2))

ENDIF

!     ------------------------------------------------------------------

!*       2.4  SIGNAL BUFFER HAS BEEN USED
IF(LSLAG.AND.(.NOT.LMESSP)) THEN
  IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSAG,NDGUN))
  IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGENG,NDGUX))
  DO JGL = IGLST,IGLEN
    IPCTR=NLATPBF(JGL)
    IDONE=MDONEBUF(IPCTR,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,LMLTSK)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG2LGAD


