      SUBROUTINE CPG2LGAD(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB2,PGM,
     &                    PUT1,PVT1,PSPT1)

      USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,
     &            NPROMA
      USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LMESSP
      USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NBFPSL1  ,
     &            NBFPSL2  ,NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NSLWIDE  ,
     &            NSLB1    ,NSLB2    ,NFLDSLB1 ,NFLDSLB2 ,NSLB1EV  ,
     &            NSLB2EV
      USE PTRSLB2  , ONLY : MSLB2U1,MSLB2V1,MSLB2SP1

#ifdef DOC
!**** *CPG2LGAD* - Grid point calculations 2D lagged part .(ADJ.)

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part (adjoint).
!           Currently coded only for the Eulerian scheme.
!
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
!         PB2       : buffer for quantities at the arrival grid-point.    (O)
!         PGM       : mapping factor.                                     (I)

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     ASSOCIATED WITH INPUT IN CPG2LAG:
      CHARACTER*1,INTENT(IN) ::  CDCONF
      INTEGER,INTENT(IN) ::  KGL1
      INTEGER,INTENT(IN) ::  KGL2
      INTEGER,INTENT(IN) ::  KNUMB
      INTEGER,INTENT(IN) ::  KSTGLO
      REAL,INTENT(OUT) ::  PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL,INTENT(IN) ::  PGM  (NPROMA)

!     ASSOCIATED WITH OUTPUT IN CPG2LAG:
      REAL,INTENT(INOUT) ::  PUT1(NPROMA)
      REAL,INTENT(INOUT) ::  PVT1(NPROMA)
      REAL,INTENT(INOUT) ::  PSPT1(NPROMA)

!     LOCAL:
      INTEGER IBUFP1(NDGSAG:NDGENG)

      INTERFACE
#include "mgetbuf.h"
      END INTERFACE

!     ------------------------------------------------------------------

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
        IUSE=NSLBCT(6,IPCT)
        IB2 =MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &               LMLTSK,LLNEWB)
      ENDIF

      IF (LSLAG) THEN
        IF (LMESSP) THEN
          IB1=1
        ELSE
          IPCT=NLATPBF(KGL1)
          IUSE=NSLBCT(5,IPCT)
          IB1 = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,
     &                  LMLTSK,LLNEWB)
        ENDIF
      ENDIF

      IF(LLNEWB) THEN
        PB2(:,:,IB2)=0.
      ENDIF

!*       1.3   BUFFER POINTER

      IF(LSLAG.AND.(.NOT.LMESSP)) THEN
        DO JGL=NDGSAG,NDGENG
          IBUFP1(JGL)=0
        ENDDO
        IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSAG,NDGUN))
        IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGENG,NDGUX))
        DO JGL = IGLST,IGLEN
          IPCTY=NLATPBF(JGL)
          IUSEY=NSLBCT(5,IPCTY)
          IBUFP1(JGL)=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,
     &                NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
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

        CALL ABOR1(' CPG2LGAD: ADJOINT NOT CODED FOR S.L 2D')
        IFLDX=NFLDSLB1
!!      CALL LADINEAD(IST,IEND,KASLB1,NPROMA,1,IFLDX,NSLB1,IBUFP1
!!   &   ,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,PGNORDL
!!   &   ,PGNORDM,PRINDX,PRINDY
!!   &   ,PB1(1,MSLB1UR0,1),PB1(1,MSLB1VR0,1)
!!   &   ,PB2(1,MSLB2URL,IB2),PB2(1,MSLB2VRL,IB2)
!!   &   ,PB1(1,MSLB1U0,1),PB1(1,MSLB1V0,1),PB1(1,MSLB1SP0,1)
!!   &   ,PB1(1,MSLB1U9,1),PB1(1,MSLB1V9,1),PB1(1,MSLB1SP9,1)
!!   &   ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)
!!   &   ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2SP1,IB2))

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2LGAD

