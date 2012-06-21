      SUBROUTINE SC2RDT9(KSTA,KEND,KJUMP,KPCT,KFIELDS
     & ,PDIVT9,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9,PSPT9
     & ,PTT9L,PTT9M,PSPT9L,PSPT9M
     & ,PSPD9,PSVD9,PSPD9L,PSVD9L,PSPD9M,PSVD9M
     & ,PEDOTT9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PSVDNLT9,PSPDNLT9,PYNLT9
     & ,PVORT9,PUT9L,PVT9L )

!**** *SC2RDT9* - Read in gridpoint array from work file

!     Purpose.  Read in the t-dt gridpoint array from work file
!     --------  or alternativly read from grid-point buffer.
!               Optionally the fields are unpacked after reading.
!               Release gridpoint array.

!**   Interface.
!     ----------
!        *CALL* *SC2RDT9(...)*

!        Explicit arguments :
!        --------------------
!        abbreviations: 
!         NH = non hydrostatic; NL = non linear; SI = semi-implicit.

!         INPUT:
!           KSTA       - start of work.
!           KEND       - depth of work.
!           KJUMP      - jump.
!           KPCT       - packet number.
!           KFIELDS    - number of fields stored in the buffer.

!         OUTPUT:
!           PDIVT9     - t-dt divergence.
!           PUT9       - t-dt U-wind.
!           PVT9       - t-dt V-wind.
!           PTT9       - t-dt temperature.
!           PQT9       - t-dt moisture.
!           PO3T9      - t-dt grid-point ozone.
!           PLT9       - t-dt liquid water.
!           PIT9       - t-dt ice.
!           PAT9       - t-dt cloud fraction.
!           PSVT9      - t-dt passive scalars.
!           PSPT9      - t-dt ps or ln(ps) according to 'nlosp'.
!           PTT9L      - zonal derivative of t-dt temperature. 
!           PTT9M      - meridian derivative of t-dt temperature.
!           PSPT9L     - zonal derivative of t-dt ps or ln(ps).
!           PSPT9M     - meridian derivative of t-dt ps or ln(ps).
!           PSPD9      - t-dt rescaled pressure departure 'Pcha' (NH).
!           PSVD9      - t-dt rescaled pseudo vertical divergence 'dcha' (NH).
!           PSPD9L     - zonal derivative of t-dt 'Pcha' (NH).
!           PSVD9L     - zonal derivative of t-dt 'dcha' (NH).
!           PSPD9M     - meridian derivative of t-dt 'Pcha' (NH).
!           PSVD9M     - meridian derivative of t-dt 'dcha' (NH).
!           PEDOTT9    - t-dt 'eta dot' (used in SL2TL for traj research).
!           PUNLT9     - t-dt NL term for extrapolation in 2TLSL U-wind eqn.
!           PVNLT9     - t-dt NL term for extrapolation in 2TLSL V-wind eqn.
!           PTNLT9     - t-dt NL term for extrapolation in 2TLSL T eqn.
!           PSPNLT9    - t-dt NL term for extrapolation in 2TLSL continuity eq.
!           PSVDNLT9   - t-dt NL term for extrapolation in 2TLSL 'dcha' eqn.
!           PSPDNLT9   - t-dt NL term for extrapolation in 2TLSL 'Pcha' eqn.
!           PYNLT9     - t-dt NL term for extrapolation in 2TLSL eqns,
!                        relative to the 'Y' term (NL SI terms).
!           PVORT9     - t-dt vorticity.
!           PUT9L      - zonal derivative of t-dt U-wind.
!           PVT9L      - zonal derivative of t-dt V-wind.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      EMPTB
!      MIOREAD
!      Is called by CPG, CPGAD, CPGTL, CPG2, CPG2AD, CPG2TL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MIO documentation

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        Modified : 92-12-20 M.Hamrud - packing and compacting of fields
!        Modified OCT 1995 by K. YESSAD:
!          - Update dimension of P(X)NLT9 for accurate 2TL SL scheme.
!        Modified : 96-03 A. Untch - grid-point prognostic ozone
!        Modified : 96-05-05 L.Isaksen - Adapted for Message Passing
!        Modified MAY 1996 by K. YESSAD and R. BUBNOVA:
!          - SL scheme for non-hydrostatic model.
!        Modified : 98-01-07 E.Holm - Include spectral ozone switch
!        Modified : 98-01-19 C. Temperton - 2TL SL scheme for SWE model
!        Modified : 98-07-31 by K. YESSAD: cleanings
!          - No longer third dimension to 'NLT9' arrays (removal of VESLA).
!          - Correction of false comments.
!          - Complete declaration of dummy arguments.
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NPROMA   ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPO3    ,LSPL     ,LSPI     ,LSPA
      USE YOMCT0   , ONLY : LIOTMDT  ,LTWOTL   ,LNHDYN   ,LVSLWBC
      USE YOMIOS   , ONLY : NIOTMDT  ,NPCKFT9  ,NEXPBT9
      USE YOMGT9B  , ONLY : NLENGT9B ,GT9BUF   ,NSTAGT9B

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER,INTENT(IN) ::  KSTA
      INTEGER,INTENT(IN) ::  KEND
      INTEGER,INTENT(IN) ::  KJUMP
      INTEGER,INTENT(IN) ::  KPCT
      INTEGER,INTENT(IN) ::  KFIELDS

!     OUTPUT:
      REAL,INTENT(OUT) ::  PDIVT9  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PUT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PVT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PTT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PQT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PO3T9   (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PLT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PIT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PAT9    (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSVT9   (NPROMA,NFLEVG,NFPASS)
      REAL,INTENT(OUT) ::  PSPT9   (NPROMA)
      REAL,INTENT(OUT) ::  PTT9L   (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PTT9M   (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSPT9L  (NPROMA)
      REAL,INTENT(OUT) ::  PSPT9M  (NPROMA)
      REAL,INTENT(OUT) ::  PSPD9   (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSVD9   (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSPD9L  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSVD9L  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSPD9M  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSVD9M  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PEDOTT9 (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PUNLT9  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PVNLT9  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PTNLT9  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSPNLT9 (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSVDNLT9(NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PSPDNLT9(NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PYNLT9  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PVORT9  (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PUT9L   (NPROMA,NFLEVG)
      REAL,INTENT(OUT) ::  PVT9L   (NPROMA,NFLEVG)

!     LOCAL:
      REAL ZGPB    (((NPROMA*KFIELDS-1)/512+1)*512)
      INTEGER LOC

      INTERFACE
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    READ IN GRIDPOINT ARRAY.
!              ------------------------

!*       1.1       CALCULATE LENGTHS

      ILEN   = NPROMA*KFIELDS
      IWORDS = KEND-KSTA+1

!*       1.2       READ IN BUFFER

      IF(LIOTMDT) THEN
        IZGPB = LOC(ZGPB)
        IREC=KPCT-NDGSA+1
        ILENR=0
        CALL MIOREAD(NIOTMDT,IREC,ILENR,IZGPB,'WAIT')
        ISTA=1
      ELSE
        ILENB   = NLENGT9B
        IJUMP=KJUMP-1
        IF (NPCKFT9.EQ.1) THEN
          ISTAGPB = NSTAGT9B(KPCT)+1+IJUMP*KFIELDS
        ELSE
!         * It is assumed that GT9BUF data always is read/written in
!           NPROMA chunks (except for the last potentially smaller chunk).
!           Restrictions are necessary because reading/writing of packed
!           data has to start on a word boundary.
          IBLOCKS=IJUMP/NPROMA
          IF (IBLOCKS*NPROMA.NE.IJUMP)
     &     CALL ABOR1('SC2RDT9: INCONSISTENT WRITING OF PACKED DATA')
          IPCKUNIT = (NPROMA+NPCKFT9-1)/NPCKFT9
          ISTAGPB = NSTAGT9B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF
      ENDIF

      IF (LTWOTL) THEN
        IF(LIOTMDT) THEN
          DO JF=1,NFLEVG  
            CALL EMPTB(IWORDS,PUT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            CALL EMPTB(IWORDS,PVT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            IF (NFLEVG.GT.1) THEN
              CALL EMPTB(IWORDS,PEDOTT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PUNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PVNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF (NFTHER.GT.0) THEN
              CALL EMPTB(IWORDS,PTNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            CALL EMPTB(IWORDS,PSPNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            IF (LNHDYN) THEN
              CALL EMPTB(IWORDS,PSVDNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSPDNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PYNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO
        ELSE  
          DO JF=1,NFLEVG
            CALL EMPTB(IWORDS,PUT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            CALL EMPTB(IWORDS,PVT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            IF (NFLEVG.GT.1) THEN
              CALL EMPTB(IWORDS,PEDOTT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PUNLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PVNLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF (NFTHER.GT.0) THEN
              CALL EMPTB(IWORDS,PTNLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            CALL EMPTB(IWORDS,PSPNLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            IF (LNHDYN) THEN
              CALL EMPTB(IWORDS,PSVDNLT9(KSTA,JF),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSPDNLT9(KSTA,JF),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PYNLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO
        ENDIF
      ELSE  
        IF(LIOTMDT) THEN
          DO JF=1,NFLEVG  
            CALL EMPTB(IWORDS,PDIVT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            CALL EMPTB(IWORDS,PUT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            CALL EMPTB(IWORDS,PVT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            IF (LVSLWBC) THEN
              CALL EMPTB(IWORDS,PVORT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PUT9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PVT9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(NFTHER.GT.0) THEN
              CALL EMPTB(IWORDS,PTT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PQT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PTT9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PTT9M(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPO3.OR.LGPO3) THEN
              CALL EMPTB(IWORDS,PO3T9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              CALL EMPTB(IWORDS,PLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              CALL EMPTB(IWORDS,PIT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              CALL EMPTB(IWORDS,PAT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LNHDYN) THEN
              CALL EMPTB(IWORDS,PSPD9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSVD9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSPD9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSVD9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSPD9M(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSVD9M(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO  
          DO JVAR=1,NFPASS
            DO JF=1,NFLEVG
              CALL EMPTB(IWORDS,PSVT9(KSTA,JF,JVAR),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDDO
          ENDDO  
          CALL EMPTB(IWORDS,PSPT9(KSTA),ZGPB,ILENR,ISTA,
     &     NPCKFT9,NEXPBT9)
          CALL EMPTB(IWORDS,PSPT9L(KSTA),ZGPB,ILENR,ISTA,
     &     NPCKFT9,NEXPBT9)
          CALL EMPTB(IWORDS,PSPT9M(KSTA),ZGPB,ILENR,ISTA,
     &     NPCKFT9,NEXPBT9)
        ELSE
          DO JF=1,NFLEVG  
            CALL EMPTB(IWORDS,PDIVT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            CALL EMPTB(IWORDS,PUT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            CALL EMPTB(IWORDS,PVT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            IF (LVSLWBC) THEN
              CALL EMPTB(IWORDS,PVORT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PUT9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PVT9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(NFTHER.GT.0) THEN
              CALL EMPTB(IWORDS,PTT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PQT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PTT9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &        NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PTT9M(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPO3.OR.LGPO3) THEN
              CALL EMPTB(IWORDS,PO3T9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              CALL EMPTB(IWORDS,PLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              CALL EMPTB(IWORDS,PIT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              CALL EMPTB(IWORDS,PAT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LNHDYN) THEN
              CALL EMPTB(IWORDS,PSPD9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSVD9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSPD9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSVD9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSPD9M(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL EMPTB(IWORDS,PSVD9M(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO  

          DO JVAR=1,NFPASS
            DO JF=1,NFLEVG
              CALL EMPTB(IWORDS,PSVT9(KSTA,JF,JVAR),GT9BUF,ILENB,
     &         ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDDO
          ENDDO  

          CALL EMPTB(IWORDS,PSPT9(KSTA),GT9BUF,ILENB,ISTAGPB,
     &     NPCKFT9,NEXPBT9)
          CALL EMPTB(IWORDS,PSPT9L(KSTA),GT9BUF,ILENB,ISTAGPB,
     &     NPCKFT9,NEXPBT9)
          CALL EMPTB(IWORDS,PSPT9M(KSTA),GT9BUF,ILENB,ISTAGPB,
     &     NPCKFT9,NEXPBT9)
        ENDIF
      ENDIF 


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDT9

