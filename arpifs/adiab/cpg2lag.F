      SUBROUTINE CPG2LAG(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KASLB1,PB1,PB2,
     & PGM,PGEMU,PGSQM2,PGECLO,PGESLO,POROG,
     & PGNORDL,PGNORDM,PCOLON,PSILON,PRINDX,PRINDY,
     & PUT1,PVT1,PSPT1)

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NPROMA
      USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LCUD     ,LMESSP
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NBFPSL1  ,NBFPSL2  ,
     &            NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NSLWIDE  ,NSLB1    ,
     &            NSLB2    ,NFLDSLB1 ,NFLDSLB2 ,NSLB1EV  ,NSLB2EV
      USE YOMDYN   , ONLY : NWLAG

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
!         CDCONF    : configuration of work
!         KGL1,KGL2 : first and last latitude of computations
!         KNUMB     : number of elements of arrays for which computations
!                     are performed (used in message passing version)
!         KSTGLO    : global offset (used in message passing version)
!         PB1       : buffer for semi-Lagrangian quantities to be
!                     interpolated.
!         PB2       : buffer for quantities at the arrival grid-point.
!         PGM       : mapping factor.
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

!        OUTPUT:
!         PUT1      : u at time t+dt
!         PVT1      : v at time t+dt
!         PSPT1     : surface pressure variable at time t+dt

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     INPUT:
      CHARACTER*1 CDCONF
      REAL PB1  (KASLB1,NFLDSLB1,NSLB1)
      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL PGM    (NPROMA)
      REAL PGEMU  (NPROMA)
      REAL PGSQM2 (NPROMA)
      REAL PGECLO (NPROMA)
      REAL PGESLO (NPROMA)
      REAL POROG  (NPROMA)
      REAL PGNORDL(NPROMA)
      REAL PGNORDM(NPROMA)
      REAL PCOLON (NPROMA)
      REAL PSILON (NPROMA)
      REAL PRINDX (NPROMA)
      REAL PRINDY (NPROMA)
!     OUTPUT:
      REAL PUT1(NPROMA), PVT1(NPROMA), PSPT1(NPROMA)
!     LOCAL:
      INTEGER IBUFP1(NDGSA:NDGEN)

      INTERFACE
#include "mfindbuf.h"
#include "mdonebuf.h"
      END INTERFACE

!     ------------------------------------------------------------------
!*       1.    Interface to global arrays.
!              ---------------------------

!*       1.1   INITIAL COMPUTATIONS


!*       1.2   SEMI-LAGRANGIAN BUFFERS
      IF (LMESSP) THEN
        IST   = 1
        IEND  = KNUMB
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
      ENDIF
      IPCT=NLATPBF(KGL1)
      IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
      ISLBUF2 = 1
      ISLB2U1 = ISLBUF2
      ISLB2V1 = ISLB2U1 + 1
      ISLB2SP1= ISLB2V1 + 1
!   The next two are added to allow the L2TLFF option:
!   (call to LADINE is also changed)
      ISLB2USI= ISLB2SP1 + 1
      ISLB2VSI= ISLB2USI + 1
!   The next two are added to allow the LSETTLS option:
!   (call to LADINE is also changed)
      ISLB2URL= ISLB2VSI + 1
      ISLB2VRL= ISLB2URL + 1
      IF (LSLAG) THEN
        IPCT=NLATPBF(KGL1)
        IB1 = MFINDBUF(IPCT,NBFPSL1,NSLB1)
        ISLBUF1 = 1
        ISLB1U9 = ISLBUF1
        ISLB1V9 = ISLB1U9   + 1
        ISLB1SP9= ISLB1V9   + 1
        IF (NWLAG.EQ.1) THEN
!          useless ISLB1U0 and ISLB1V0, 
!          has to be set to any value between 1 and NFLDSLB1
!          to avoid false warning of 'out of bounds' when calling LADINE.
          ISLB1U0 = ISLB1U9
          ISLB1V0 = ISLB1V9
          ISLB1SP0= ISLB1SP9  + 1
        ELSEIF (NWLAG.EQ.3) THEN
          ISLB1U0 = ISLB1SP9  + 1
          ISLB1V0 = ISLB1U0   + 1
          ISLB1SP0= ISLB1V0   + 1
        ENDIF
        ISLB1UR0= ISLB1SP0  + 1
        ISLB1VR0= ISLB1UR0  + 1
        IF (LCUD) THEN
          ISLBUF1D= ISLB1VR0  + 1
        ELSE
!          useless ISLBUF1D, has to be set to any value between 1 and NFLDSLB1
!          to avoid false warning of 'out of bounds' when calling LADINE.
          ISLBUF1D=1
        ENDIF
      ENDIF

!*       1.4   BUFFER POINTER
      IF(LSLAG) THEN
        DO JGL=NDGSA,NDGEN
          IBUFP1(JGL)=0
        ENDDO
        IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
        IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
        DO JGL = IGLST,IGLEN
          IPCTR=NLATPBF(JGL)
          IBUFP1(JGL)=MFINDBUF(IPCTR,NBFPSL1,NSLB1)
        ENDDO
      ENDIF
!     ------------------------------------------------------------------
!*       2.   LAGGED PART OF GRIDPOINT COMPUTATIONS
!             -------------------------------------

      IF(LSLAG) THEN

!*       2.1  SEMI-LAGRANGIAN
        IFLDX=NFLDSLB1
        CALL LADINE(KGL1,KGL2,KASLB1,NPROMA,1,IFLDX,NSLB1,IBUFP1
     &   ,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,PGNORDL
     &   ,PGNORDM,POROG,PRINDX,PRINDY
     &   ,PB1(1,ISLB1UR0,1),PB1(1,ISLB1VR0,1)
     &   ,PB2(1,ISLB2URL,IB2)  ,PB2(1,ISLB2VRL,IB2)
     &   ,PB1(1,ISLB1U0,1) ,PB1(1,ISLB1V0,1),PB1(1,ISLB1SP0,1)
     &   ,PB1(1,ISLB1U9,1) ,PB1(1,ISLB1V9,1),PB1(1,ISLB1SP9,1)
     &   ,PB1(1,ISLBUF1D,1),PB2(1,ISLB2U1,IB2),PB2(1,ISLB2V1,IB2)
     &   ,PB2(1,ISLB2SP1,IB2),PB2(1,ISLB2USI,IB2),PB2(1,ISLB2VSI,IB2))

      ENDIF

!*       2.3  COMMON PART
      DO JROF=IST,IEND
        PUT1(JROF)=PB2(JROF,ISLB2U1,IB2)
        PVT1(JROF)=PB2(JROF,ISLB2V1,IB2)
        PSPT1(JROF)=PB2(JROF,ISLB2SP1,IB2)
      ENDDO

!*       2.4  SIGNAL BUFFER HAS BEEN USED
      IF (LSLAG) THEN
        IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
        IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
        DO JGL = IGLST,IGLEN
          IPCTR=NLATPBF(JGL)
          IDONE=MDONEBUF(IPCTR,NBFPSL1,NSLB1,
     &     NLOCKSL1,NSLB1EV,LMLTSK)
        ENDDO
      ENDIF
      DO JGL=KGL1,KGL2
        IPCTR=NLATPBF(JGL)
        IDONE=MDONEBUF(IPCTR,NBFPSL2,NSLB2,
     &   NLOCKSL2,NSLB2EV,LMLTSK)
      ENDDO

!*       2.5  DIVIDE BY MAP FACTOR
      DO JROF=IST,IEND
        PUT1  (JROF)=PUT1  (JROF)/PGM(JROF)
        PVT1  (JROF)=PVT1  (JROF)/PGM(JROF)
      ENDDO
!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CPG2LAG




