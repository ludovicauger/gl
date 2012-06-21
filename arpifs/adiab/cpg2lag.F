      SUBROUTINE CPG2LAG(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KASLB1,PB1,PB2,
     & PGM,PGEMU,PGSQM2,PGECLO,PGESLO,POROG,
     & PGNORDL,PGNORDM,PCOLON,PSILON,PRINDX,PRINDY,
     & PUT1,PVT1,PSPT1)

      USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,
     &            NPROMA
      USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LMESSP
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NBFPSL1  ,NBFPSL2  ,
     &            NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NSLWIDE  ,NSLB1    ,
     &            NSLB2    ,NFLDSLB1 ,NFLDSLB2 ,NSLB1EV  ,NSLB2EV
      USE PTRSLB1  , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1U0  ,MSLB1V0  ,
     &            MSLB1SP0 ,MSLB1U9  ,MSLB1V9  ,MSLB1SP9
      USE PTRSLB2  , ONLY : MSLB2USI,MSLB2VSI,MSLB2U1,MSLB2V1,MSLB2SP1,
     &            MSLB2URL ,MSLB2VRL

#ifdef DOC
!**** *CPG2LAG* - Grid point calculations 2D lagged part .

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPG2LAG(...)*

!        Explicit arguments :
!        --------------------

!        INPUT:
!         CDCONF    : configuration of work (currently useless).
!         KGL1,KGL2 : first and last latitude of computations
!         KNUMB     : number of elements of arrays for which computations
!                     are performed (used in message passing version)
!         KSTGLO    : global offset (used in message passing version)
!         KASLB1    : horizontal dimension for semi-Lagrangian buffer.
!         PB1       : buffer for semi-Lagrangian quantities to be interpolated.
!         PB2       : buffer for quantities at the arrival grid-point.
!         PGM       : mapping factor.
!         PGEMU     : sinus of the grid-point geographical latitude.
!         PGSQM2    : cosinus of the grid-point geographical latitude.
!         PGECLO    : cosinus of the grid-point geographical longitude.
!         PGESLO    : sinus of the grid-point geographical longitude.
!         POROG     : orography (currently useless).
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

!        OUTPUT:
!         PUT1      : t+dt U-wind.
!         PVT1      : t+dt V-wind.
!         PSPT1     : t+dt equivalent height.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Calls LADINE.
!      Is called by SCAN2MSM, SCAN2MDM.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-02-01
!      D.Dent   : 92-06-25   Remove event logic
!      Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation for SL scheme.
!      K. YESSAD (JAN 1995):
!            - Simplification of treatment of NVLAG=2 formulation of
!              continuity equation (buffer SLB1WR0 no longer required).
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!      Modified 97-06-20 by K. YESSAD (bug correction)
!      Modified 97-05-14 by C.Temperton (NWLAG=3, NVLAG=3 options added)
!      Modified 98-01-19 by C.Temperton (L2TLFF option in 2TL SL scheme)
!      Modified 98-03-04 by C.Temperton (LSETTLS option in 2TL SL scheme)
!      Modified 98-07-31 by K. YESSAD and C. TEMPERTON: cleaning
!        - removal of CUD-5 interpolations.
!        - use of PTRSLB1 and PTRSLB2 pointers.
!        - correction of false comments.
!        - complete declaration of dummy arguments.
!        - make the code more consistent with the one of CPGLAG, especially DM.
!        - adapt to LADINE cleanings.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     INPUT:
      CHARACTER*1,INTENT(IN) ::  CDCONF
      INTEGER,INTENT(IN) ::  KGL1
      INTEGER,INTENT(IN) ::  KGL2
      INTEGER,INTENT(IN) ::  KNUMB
      INTEGER,INTENT(IN) ::  KSTGLO
      INTEGER,INTENT(IN) ::  KASLB1
      REAL,INTENT(IN) ::  PB1  (KASLB1,NFLDSLB1,NSLB1)
      REAL,INTENT(IN) ::  PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL,INTENT(IN) ::  PGM    (NPROMA)
      REAL,INTENT(IN) ::  PGEMU  (NPROMA)
      REAL,INTENT(IN) ::  PGSQM2 (NPROMA)
      REAL,INTENT(IN) ::  PGECLO (NPROMA)
      REAL,INTENT(IN) ::  PGESLO (NPROMA)
      REAL,INTENT(IN) ::  POROG  (NPROMA)
      REAL,INTENT(IN) ::  PGNORDL(NPROMA)
      REAL,INTENT(IN) ::  PGNORDM(NPROMA)
      REAL,INTENT(IN) ::  PCOLON (NPROMA)
      REAL,INTENT(IN) ::  PSILON (NPROMA)
      REAL,INTENT(IN) ::  PRINDX (NPROMA)
      REAL,INTENT(IN) ::  PRINDY (NPROMA)

!     OUTPUT:
      REAL,INTENT(OUT) ::  PUT1(NPROMA)
      REAL,INTENT(OUT) ::  PVT1(NPROMA)
      REAL,INTENT(OUT) ::  PSPT1(NPROMA)

!     LOCAL:
      INTEGER IBUFP1(NDGSAG:NDGENG)

      INTERFACE
#include "mfindbuf.h"
#include "mdonebuf.h"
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

      IPCT=NLATPBF(KGL1)
      IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
      IF (LSLAG) THEN
        IPCT=NLATPBF(KGL1)
        IB1 = MFINDBUF(IPCT,NBFPSL1,NSLB1)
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

!*       2.1  LAGGED SEMI-LAGRANGIAN CALCULATIONS

      IF(LSLAG) THEN

        IFLDX=NFLDSLB1
        CALL LADINE(IST,IEND,KASLB1,NPROMA,1,IFLDX,NSLB1,IBUFP1
     &   ,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,PGNORDL
     &   ,PGNORDM,PRINDX,PRINDY
     &   ,PB1(1,MSLB1UR0,1),PB1(1,MSLB1VR0,1)
     &   ,PB2(1,MSLB2URL,IB2),PB2(1,MSLB2VRL,IB2)
     &   ,PB1(1,MSLB1U0,1),PB1(1,MSLB1V0,1),PB1(1,MSLB1SP0,1)
     &   ,PB1(1,MSLB1U9,1),PB1(1,MSLB1V9,1),PB1(1,MSLB1SP9,1)
     &   ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2)
     &   ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2SP1,IB2))

      ENDIF

!*       2.2  COMMON PART FOR LAGGED EUL AND SL CALCULATIONS.

      DO JROF=IST,IEND
        PUT1(JROF)=PB2(JROF,MSLB2U1,IB2)
        PVT1(JROF)=PB2(JROF,MSLB2V1,IB2)
        PSPT1(JROF)=PB2(JROF,MSLB2SP1,IB2)
      ENDDO

!*       2.3  SIGNAL BUFFER HAS BEEN USED

      IF (.NOT.LMESSP) THEN
        IF (LSLAG) THEN
          IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSAG,NDGUN))
          IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGENG,NDGUX))
          DO JGL = IGLST,IGLEN
            IPCTR=NLATPBF(JGL)
            IDONE=MDONEBUF(IPCTR,NBFPSL1,NSLB1,
     &       NLOCKSL1,NSLB1EV,LMLTSK)
          ENDDO
        ENDIF
        DO JGL=KGL1,KGL2
          IPCTR=NLATPBF(JGL)
          IDONE=MDONEBUF(IPCTR,NBFPSL2,NSLB2,
     &     NLOCKSL2,NSLB2EV,LMLTSK)
        ENDDO
      ENDIF

!*       2.4  DIVIDE BY MAP FACTOR

      DO JROF=IST,IEND
        PUT1(JROF)=PUT1(JROF)/PGM(JROF)
        PVT1(JROF)=PVT1(JROF)/PGM(JROF)
      ENDDO

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CPG2LAG
