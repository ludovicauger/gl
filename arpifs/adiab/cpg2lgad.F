      SUBROUTINE CPG2LGAD(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB2,PGM,
     &                    PUT1,PVT1,PSPT1)

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NPROMA
      USE YOMCT0   , ONLY : LMLTSK   ,LSLAG    ,LMESSP
      USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NBFPSL1  ,
     &            NBFPSL2  ,NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,NSLWIDE  ,
     &            NSLB1    ,NSLB2    ,NFLDSLB2 ,NSLB1EV  ,NSLB2EV

#ifdef DOC
!**** *CPG2LGAD* - Grid point calculations 2D lagged part .(ADJ.)

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part.
!                                                   (adjoint)
!**   Interface.
!     ----------
!        *CALL* *CPG2LGAD(...)*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        KGL1,KGL2 : first and last latitude of computations
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : Global offset for surface fields
!        PB2       : semi-Lagrangian buffer 2
!        PGM       : map factor
!        PUT1      : u at time t+dt
!        PVT1      : v at time t+dt
!        PSPT1     : surface pressure variable at time t+dt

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
!        J.N. Thepaut  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-04-01
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF
      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL PGM  (NPROMA)
      REAL PUT1 (NPROMA)
      REAL PVT1 (NPROMA)
      REAL PSPT1(NPROMA)

!     ------------------------------------------------------------------

!     Local arrays.
!     -------------

      INTEGER IBUFP1(NDGSA:NDGEN)

      INTERFACE
#include "mgetbuf.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS


!*       1.2   SEMI-LAGRANGIAN BUFFERS

      IF (LMESSP) THEN
        IST =1
        IEND=KNUMB
      ELSE
        IST =NDIST(KGL1)
        IEND=NDIEND(KGL2)
      ENDIF
      IF (LMESSP) THEN
        IB2=(KSTGLO-1)/NPROMA+1
      ELSE
        IPCT=NLATPBF(KGL1)
        IUSE=NSLBCT(6,IPCT)
        IB2 =MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &               LMLTSK,LLNEWB)
      ENDIF
      ISLBUF2 = 1
      ISLB2U1 = ISLBUF2
      ISLB2V1 = ISLB2U1 + 1
      ISLB2SP1= ISLB2V1 + 1
      IF(LLNEWB) THEN
        PB2(:,:,IB2)=0.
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
        ISLBUF1 = 1
        ISLB1U9 = ISLBUF1
        ISLB1V9 = ISLB1U9   + 1
        ISLB1SP9= ISLB1V9   + 1
        ISLB1SP0= ISLB1SP9  + 1
        ISLB1UR0= ISLB1SP0  + 1
        ISLB1VR0= ISLB1UR0  + 1
        ISLBUF1D= ISLB1VR0  + 1
        IURL = ISLB1UR0
        IVRL = ISLB1VR0
      ENDIF

!*       1.4   BUFFER POINTER

      IF(LSLAG.AND..NOT.LMESSP) THEN
        IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
        IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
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

!*       2.2  EULERIAN

      IF(.NOT.LSLAG) THEN
        DO JROF=IST,IEND
          PB2(JROF,ISLB2U1,IB2)=PB2(JROF,ISLB2U1,IB2)+PUT1(JROF)
          PB2(JROF,ISLB2V1,IB2)=PB2(JROF,ISLB2V1,IB2)+PVT1(JROF)
        ENDDO
        DO JROF=IST,IEND
          PB2(JROF,ISLB2SP1,IB2)=PB2(JROF,ISLB2SP1,IB2)+PSPT1(JROF)
        ENDDO

!*       2.1  SEMI-LAGRANGIAN

      ELSE
!       IFLDX=NFLDSLB1
!       CALL LADINEAD(KGL1,KGL2,NPROMA,1,IFLDX,NSLB1,IBUFP1
!    S              ,SLB1UR0,SLB1VR0,URL,VRL
!    S              ,SLB1U0,SLB1V0,SLB1SP0,SLB1WR0,SLB1U9,SLB1V9,SLB1SP9
!    S              ,PUT1,PVT1,PSPT1)

      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2LGAD

