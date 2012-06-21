      SUBROUTINE HPOSLAG(KGL1,KGL2,KFPB1,KFPB2,KFLDFPB,
     &                   KDYN,KPHY,KAFPB1,CDCONF,KFPVT0,PFPBUF1,PFPBUF2)


      USE YOMCT0   , ONLY : LMLTSK   ,LMESSP
      USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,
     &            NDGSAFPH ,NDGENFPH
      USE YOMSC2   , ONLY : NSTABUF  ,NBFPFP1  ,NBFPFP2  ,NLATPBF  ,
     &            NFPB1EV  ,NFPB2EV  ,NFPWIDE  ,NLOCKFP1 ,NLOCKFP2
      USE YOMMP    , ONLY : NFPOFF

#ifdef DOC

!**** *HPOSLAG*  - FULL-POS: 
!                  HORIZONTAL INTERPOLATION AT PP. POINTS - LAGGED PART

!                  Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        MANAGEMENT OF THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!**   INTERFACE.
!     ----------
!       *CALL* *HPOSLAG*

!        EXPLICIT ARGUMENTS
!        --------------------
!          Variables KFPB1,KFPB2,KFLDFPB,KDYN,KPHY,CDCONF,KFPVT0 are DM-global.
!          Variables KGL1,KGL2,KAFPB1,PFPBUF1,PFPBUF2 are DM-local.

!          All dummy arguments are input variables.

!          KGL1   : first latitude of computation
!          KGL2   : last latitude of computation
!          KFPB1  : number of packets in buffer 1
!                   KFPB1 is necessary equal to 1 if distributed memory.
!          KFPB2  : number of packets in buffer 2
!                   KFPB2 is necessary equal to 1 if distributed memory.
!          KFLDFPB: number of fields in the output post-processing buffer
!          KDYN   : number of input dynamic fields
!          KPHY   : number of input physical fields
!          KAFPB1 : horizontal dimension of a field in the buffer
!          CDCONF : configuration of work
!          KFPVT0 : number of auxilary surface fields
!          PFPBUF1: interpolation buffer containing the fields to interpolate  
!          PFPBUF2: interpolation buffer containing auxillary surface fields 
!                   to interpolate           

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPOSHOR.
!      Calls functions MFINDBUF, MDONEBUF if not distributed memory.
!      Is called by SCAN2MSM,SCAN2MDM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified FEB 1997 by K. YESSAD:
!          - PFPBUF1 and PFPBUF2 dimensioned with KAFPB1, remove KPROMH.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        R. El Khatib 98-10-08 Remove useless KSTGLO, replace by KGL1, case NFPWIDE=0
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY (INPUT):
      INTEGER,INTENT(IN) :: KGL1,KGL2,KFPB1,KFPB2
      INTEGER,INTENT(IN) :: KFLDFPB,KDYN,KPHY,KAFPB1,KFPVT0
      CHARACTER*1,INTENT(IN) :: CDCONF
      REAL,INTENT(IN) :: PFPBUF1(KAFPB1,KFLDFPB,KFPB1)
      REAL,INTENT(IN) :: PFPBUF2(KAFPB1,KFPVT0,KFPB2)
!     LOCAL:
!     IBUFP1  : pointer of each packet in PFPBUF1
!     IBUFP2  : pointer of each packet in PFPBUF2
      INTEGER IBUFP1(NDGSAG:NDGENG), IBUFP2(NDGSAG:NDGENG)
      INTEGER ISTALAT(NDGSAFPH:NDGENFPH)
!     IPCT    : packet pointer of the working task
      INTEGER IPCT

      INTERFACE
#include "mfindbuf.h"
#include "mdonebuf.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS. 
!           ----------------------------

      DO JGLLOC=NDGSAFPH,NDGENFPH
        IF( LMESSP )THEN
          ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
        ELSE
          ISTALAT(JGLLOC)=NSTABUF(JGLLOC)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       1. BUFFER POINTER
!           --------------
!           Computation of IBUFP1 and IBUFP2 (useless if LMESSP=.T.).

      IF (.NOT.LMESSP) THEN
        IF (NFPWIDE.EQ.0) THEN
          IDGUN=NDGSAG
          IDGUX=NDGENG
        ELSE
          IDGUN=NDGUN
          IDGUX=NDGUX
        ENDIF
        IGLST=MAX(KGL1-NFPWIDE,MAX(NDGSAG,IDGUN))
        IGLEN=MIN(KGL2+NFPWIDE,MIN(NDGENG,IDGUX))
        DO JGL=NDGSAG,NDGENG
          IBUFP1(JGL)=0
        ENDDO
        DO JGL=IGLST,IGLEN
          IPCTR=NLATPBF(JGL)
          IBUFP1(JGL)=MFINDBUF(IPCTR,NBFPFP1,KFPB1)
        ENDDO
        IF (CDCONF.NE.'A'.AND.KFPVT0.GT.0) THEN
          DO JGL=NDGSAG,NDGENG
            IBUFP2(JGL)=0
          ENDDO
          DO JGL=IGLST,IGLEN
            IPCTR=NLATPBF(JGL)
            IBUFP2(JGL)=MFINDBUF(IPCTR,NBFPFP2,KFPB2)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       2. HORIZONTAL INTERPOLATIONS
!           -------------------------

      IPCT=NLATPBF(KGL1)
      CALL FPOSHOR(IPCT,KGL1,IBUFP1,NDGSAFPH,NDGENFPH,PFPBUF1,KAFPB1,
     &             KFLDFPB,KFPB1,
     &             KDYN,KPHY,ISTALAT,CDCONF,IBUFP2,PFPBUF2,KFPB2)

!     ------------------------------------------------------------------

!*       3. SIGNAL BUFFER HAS BEEN USED
!           ---------------------------

      IF (.NOT.LMESSP) THEN
        DO JGL=IGLST,IGLEN
          IPCTR=NLATPBF(JGL)
          IDONE=MDONEBUF(IPCTR,NBFPFP1,KFPB1,NLOCKFP1,NFPB1EV,LMLTSK)
        ENDDO
        IF (CDCONF.NE.'A'.AND.KFPVT0.GT.0) THEN
          DO JGL=IGLST,IGLEN
            IPCTR=NLATPBF(JGL)
            IDONE=MDONEBUF(IPCTR,NBFPFP2,KFPB2,NLOCKFP2,NFPB2EV,LMLTSK)
          ENDDO 
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE HPOSLAG
