      SUBROUTINE SC2WRT9(KSTA,KEND,KJUMP,KPCT,KFIELDS
     & ,PDIVT9,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9,PSPT9
     & ,PTT9L,PTT9M,PSPT9L,PSPT9M
     & ,PSPD9,PSVD9,PSPD9L,PSVD9L,PSPD9M,PSVD9M
     & ,PEDOTT9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PSVDNLT9,PSPDNLT9,PYNLT9
     & ,PVORT9,PUT9L,PVT9L )

!**** *SC2WRG* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.
!               Release gridpoint array.

!**   Interface.
!     ----------
!        *CALL* *SC2WRG(...)*

!        Explicit arguments :  KPROMA -  dimensioning         (input)
!        --------------------  KPCT   - packet number         (input)
!                              KFIELDS - number of fields     (input)
!                              KGP   - pointer to array       (input)
!                              KGPTSK - for ALLOCA            (input)
!                              KIOGP- I/O unit for workfile   (input)
!                              CDNAME - name for ALLOCA       (input)
!                              PGPBUF - grid-point buffer     (input)
!                              KBLEN  - length of PGPBUF      (input)
!                              KSTAGPB - start adress in buf. (input)
!                              LDWRITE - .TRUE. if write/copy (input)
!                              KSTA    - start adress         (input)
!                              KJUMP - start address in gp array (input)
!                              KEND    - end adress           (input)
!                              KPACK   - packing factor       (input)
!                              KEXPB - exp. bits fro packing  (input)
!                              LDIO    - .TRUE. if IO scheme  (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. MIOWRITE - write routine from MIO package
!     ---------- FILLB    - interface to packing routines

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
!        Modified : 98-01-08 E.Holm - Include spectral ozone switch
!        Modified : 98-01-19 C. Temperton - 2TL SL scheme for SWE
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NPROMA   ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPO3    ,LSPL     ,LSPI     ,LSPA
      USE YOMCT0   , ONLY : LIOTMDT  ,LTWOTL   ,LNHDYN   ,LVSLWBC
      USE YOMIOS   , ONLY : NIOTMDT  ,NPCKFT9  ,NEXPBT9
      USE YOMGT9B  , ONLY : NLENGT9B ,GT9BUF   ,NSTAGT9B

      IMPLICIT LOGICAL (L)


      REAL PDIVT9  (NPROMA,NFLEVG)
      REAL PUT9    (NPROMA,NFLEVG)
      REAL PVT9    (NPROMA,NFLEVG)
      REAL PTT9    (NPROMA,NFLEVG)
      REAL PQT9    (NPROMA,NFLEVG)
      REAL PO3T9   (NPROMA,NFLEVG)
      REAL PLT9    (NPROMA,NFLEVG)
      REAL PIT9    (NPROMA,NFLEVG)
      REAL PAT9    (NPROMA,NFLEVG)
      REAL PSVT9   (NPROMA,NFLEVG,NFPASS)
      REAL PSPT9   (NPROMA)
      REAL PTT9L   (NPROMA,NFLEVG)
      REAL PTT9M   (NPROMA,NFLEVG)
      REAL PSPT9L  (NPROMA)
      REAL PSPT9M  (NPROMA)
      REAL PSPD9   (NPROMA,NFLEVG)
      REAL PSVD9   (NPROMA,NFLEVG)
      REAL PSPD9L  (NPROMA,NFLEVG)
      REAL PSVD9L  (NPROMA,NFLEVG)
      REAL PSPD9M  (NPROMA,NFLEVG)
      REAL PSVD9M  (NPROMA,NFLEVG)
      REAL PEDOTT9 (NPROMA,NFLEVG)
      REAL PUNLT9  (NPROMA,NFLEVG,2)
      REAL PVNLT9  (NPROMA,NFLEVG,2)
      REAL PTNLT9  (NPROMA,NFLEVG,2)
      REAL PSPNLT9 (NPROMA,NFLEVG,2)
      REAL PSVDNLT9(NPROMA,NFLEVG,2)
      REAL PSPDNLT9(NPROMA,NFLEVG,2)
      REAL PYNLT9  (NPROMA,NFLEVG)
      REAL PVORT9  (NPROMA,NFLEVG)
      REAL PUT9L  (NPROMA,NFLEVG)
      REAL PVT9L  (NPROMA,NFLEVG)

      REAL ZGPB    (((NPROMA*KFIELDS-1)/512+1)*512)
      INTEGER LOC

      INTERFACE
#include "fillb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

      ILEN   = NPROMA*KFIELDS
      IWORDS = KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

      IF(LIOTMDT) THEN
        IZGPB = LOC(ZGPB)
        ILENR = ((ILEN-1)/512+1)*512
        ISTA  = 1
      ELSE
        IJUMP=KJUMP-1
        ILENB   = NLENGT9B
        IF (NPCKFT9.EQ.1) THEN
          ISTAGPB = NSTAGT9B(KPCT)+1+IJUMP*KFIELDS
        ELSE

!  It is assumed that GT9BUF data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

          IBLOCKS=IJUMP/NPROMA
          IF (IBLOCKS*NPROMA.NE.IJUMP) 
     &     CALL ABOR1('SC2WRT9: INCONSISTENT WRITING OF PACKED DATA')
          IPCKUNIT = (NPROMA+NPCKFT9-1)/NPCKFT9
          ISTAGPB = NSTAGT9B(KPCT)+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF
      ENDIF  

      IF (LTWOTL) THEN
        IF(LIOTMDT) THEN
          DO JF=1,NFLEVG  
            CALL FILLB(IWORDS,PUT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            CALL FILLB(IWORDS,PVT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            IF (NFLEVG.GT.1) THEN
              CALL FILLB(IWORDS,PEDOTT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &          NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PUNLT9(KSTA,JF,1),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PUNLT9(KSTA,JF,2),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PVNLT9(KSTA,JF,1),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PVNLT9(KSTA,JF,2),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF (NFTHER.GT.0) THEN
              CALL FILLB(IWORDS,PTNLT9(KSTA,JF,1),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PTNLT9(KSTA,JF,2),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            CALL FILLB(IWORDS,PSPNLT9(KSTA,JF,1),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            IF (NFLEVG.GT.1) THEN
              CALL FILLB(IWORDS,PSPNLT9(KSTA,JF,2),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LNHDYN) THEN
              CALL FILLB(IWORDS,PSVDNLT9(KSTA,JF,1),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVDNLT9(KSTA,JF,2),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPDNLT9(KSTA,JF,1),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPDNLT9(KSTA,JF,2),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PYNLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO
        ELSE  
          DO JF=1,NFLEVG
            CALL FILLB(IWORDS,PUT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            CALL FILLB(IWORDS,PVT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            IF (NFLEVG.GT.1) THEN
              CALL FILLB(IWORDS,PEDOTT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PUNLT9(KSTA,JF,1),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PUNLT9(KSTA,JF,2),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PVNLT9(KSTA,JF,1),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PVNLT9(KSTA,JF,2),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF (NFTHER.GT.0) THEN
              CALL FILLB(IWORDS,PTNLT9(KSTA,JF,1),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PTNLT9(KSTA,JF,2),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            CALL FILLB(IWORDS,PSPNLT9(KSTA,JF,1),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            IF (NFLEVG.GT.1) THEN
              CALL FILLB(IWORDS,PSPNLT9(KSTA,JF,2),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
            ENDIF
            IF(LNHDYN) THEN
              CALL FILLB(IWORDS,PSVDNLT9(KSTA,JF,1),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVDNLT9(KSTA,JF,2),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPDNLT9(KSTA,JF,1),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPDNLT9(KSTA,JF,2),GT9BUF,ILENB,
     &         ISTAGPB,NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PYNLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO
        ENDIF
      ELSE  
        IF(LIOTMDT) THEN
          DO JF=1,NFLEVG  
            CALL FILLB(IWORDS,PDIVT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            CALL FILLB(IWORDS,PUT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            CALL FILLB(IWORDS,PVT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &       NPCKFT9,NEXPBT9)
            IF (LVSLWBC) THEN
              CALL FILLB(IWORDS,PVORT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PUT9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PVT9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(NFTHER.GT.0) THEN
              CALL FILLB(IWORDS,PTT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PQT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PTT9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PTT9M(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPO3.OR.LGPO3) THEN
              CALL FILLB(IWORDS,PO3T9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              CALL FILLB(IWORDS,PLT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              CALL FILLB(IWORDS,PIT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              CALL FILLB(IWORDS,PAT9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LNHDYN) THEN
              CALL FILLB(IWORDS,PSPD9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVD9(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPD9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVD9L(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPD9M(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVD9M(KSTA,JF),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO  
          DO JVAR=1,NFPASS
            DO JF=1,NFLEVG
              CALL FILLB(IWORDS,PSVT9(KSTA,JF,JVAR),ZGPB,ILENR,ISTA,
     &         NPCKFT9,NEXPBT9)
            ENDDO
          ENDDO  
          CALL FILLB(IWORDS,PSPT9(KSTA),ZGPB,ILENR,ISTA,
     &     NPCKFT9,NEXPBT9)
          CALL FILLB(IWORDS,PSPT9L(KSTA),ZGPB,ILENR,ISTA,
     &     NPCKFT9,NEXPBT9)
          CALL FILLB(IWORDS,PSPT9M(KSTA),ZGPB,ILENR,ISTA,
     &     NPCKFT9,NEXPBT9)
        ELSE
          DO JF=1,NFLEVG  
            CALL FILLB(IWORDS,PDIVT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            CALL FILLB(IWORDS,PUT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            CALL FILLB(IWORDS,PVT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &       NPCKFT9,NEXPBT9)
            IF (LVSLWBC) THEN
              CALL FILLB(IWORDS,PVORT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PUT9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PVT9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(NFTHER.GT.0) THEN
              CALL FILLB(IWORDS,PTT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PQT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PTT9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PTT9M(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPO3.OR.LGPO3) THEN
              CALL FILLB(IWORDS,PO3T9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              CALL FILLB(IWORDS,PLT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              CALL FILLB(IWORDS,PIT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              CALL FILLB(IWORDS,PAT9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
            IF(LNHDYN) THEN
              CALL FILLB(IWORDS,PSPD9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVD9(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPD9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVD9L(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSPD9M(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
              CALL FILLB(IWORDS,PSVD9M(KSTA,JF),GT9BUF,ILENB,ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDIF
          ENDDO  

          DO JVAR=1,NFPASS
            DO JF=1,NFLEVG
              CALL FILLB(IWORDS,PSVT9(KSTA,JF,JVAR),GT9BUF,ILENB,
     &         ISTAGPB,
     &         NPCKFT9,NEXPBT9)
            ENDDO
          ENDDO  

          CALL FILLB(IWORDS,PSPT9(KSTA),GT9BUF,ILENB,ISTAGPB,
     &     NPCKFT9,NEXPBT9)
          CALL FILLB(IWORDS,PSPT9L(KSTA),GT9BUF,ILENB,ISTAGPB,
     &     NPCKFT9,NEXPBT9)
          CALL FILLB(IWORDS,PSPT9M(KSTA),GT9BUF,ILENB,ISTAGPB,
     &     NPCKFT9,NEXPBT9)
        ENDIF
      ENDIF 

      IF(LIOTMDT) THEN
        ILENP  = ISTA-1
        ILENRP = ((ILENP-1)/512+1)*512
        IREC   = KPCT-NDGSA+1
        CALL MIOWRITE(NIOTMDT,IREC,ILENRP,IZGPB,'WAIT')
      ENDIF  

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2WRT9

