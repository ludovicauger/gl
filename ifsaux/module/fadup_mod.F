      MODULE FADUP_MOD

!**** *FADUP_MOD*  - Duplicate FA library

!     Author.
!     -------
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012


      USE FA_MOD, ONLY : FA_COM, NEW_FA
      USE YOMHOOK, ONLY : LHOOK, DR_HOOK
      USE PARKIND1, ONLY : JPRB

      IMPLICIT NONE

#include "precision.h"

      TYPE FADUP_PARAMS

! librarie FA
        INTEGER       :: IPXTRO
        INTEGER       :: IPXLAT
        INTEGER       :: IPXNIV
        INTEGER       :: IPNXFA
        INTEGER       :: IPNXCA

        INTEGER       :: INGRIB
        INTEGER       :: INBPDG
        INTEGER       :: INBCSP
        INTEGER       :: ISTRON
        INTEGER       :: IPUILA
        INTEGER       :: IDMOPL

! fichier
        LOGICAL       :: LNOMM
        CHARACTER*256 :: CNOMF
        CHARACTER*32  :: CSTTU
        LOGICAL       :: LERFA
        LOGICAL       :: LIMST
        INTEGER       :: INIMES
        CHARACTER*32  :: CNOMC

! cadre
        INTEGER       :: ITYPTR
        INTEGER       :: ITRONC
        INTEGER       :: INLATI
        INTEGER       :: INXLON
        INTEGER       :: INIVER

        INTEGER, POINTER :: INLOPA (:) => NULL ()
        INTEGER, POINTER :: INOZPA (:) => NULL ()

        REAL (KIND=JPDBLR) :: ZSLAPO
        REAL (KIND=JPDBLR) :: ZCLOPO
        REAL (KIND=JPDBLR) :: ZSLOPO
        REAL (KIND=JPDBLR) :: ZCODIL
        REAL (KIND=JPDBLR) :: ZREFER

        REAL (KIND=JPDBLR), POINTER :: ZSINLA (:) => NULL ()
        REAL (KIND=JPDBLR), POINTER :: ZAHYBR (:) => NULL ()
        REAL (KIND=JPDBLR), POINTER :: ZBHYBR (:) => NULL ()

        LOGICAL :: LGARD

! date
        INTEGER, POINTER :: IDATEF (:) => NULL ()

!
        INTEGER :: IULOUT

      END TYPE

      TYPE (FA_COM), SAVE, ALLOCATABLE :: FA_BY_TID (:)

      CONTAINS

      SUBROUTINE FADUP_INIT ()

! Allocate one FA struct per thread

      USE OML_MOD, ONLY : OML_NUM_THREADS
      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUP_INIT',0,ZHOOK_HANDLE)

      IF (.NOT. ALLOCATED (FA_BY_TID)) THEN
        ALLOCATE (FA_BY_TID (OML_NUM_THREADS ()))
      ENDIF

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUP_INIT',1,ZHOOK_HANDLE)

      END SUBROUTINE

      SUBROUTINE FADUP1 (FA, DFP, KUNIT, KERR)

! Record necessary FA parameters

      TYPE(FA_COM)          :: FA
      TYPE(FADUP_PARAMS)    :: DFP
      INTEGER, INTENT (IN)  :: KUNIT
      INTEGER, INTENT (OUT) :: KERR
      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUP1',0,ZHOOK_HANDLE)

      DFP%IPXTRO = FA%JPXTRO
      DFP%IPXLAT = FA%JPXLAT
      DFP%IPXNIV = FA%JPXNIV
      DFP%IPNXFA = FA%JPNXFA
      DFP%IPNXCA = FA%JPNXCA

      CALL FAVORI_MT (FA,                                               &
     &                DFP%INGRIB, DFP%INBPDG, DFP%INBCSP,               &
     &                DFP%ISTRON, DFP%IPUILA, DFP%IDMOPL)

      CALL FAIOPT_MT (FA, KERR, KUNIT, DFP%LNOMM, DFP%CNOMF,            &
     &                DFP%CSTTU, DFP%LERFA, DFP%LIMST, DFP%INIMES,      &
     &                DFP%CNOMC)

      ALLOCATE (DFP%INLOPA (FA%JPXPAH), DFP%INOZPA (FA%JPXIND),         &
     &          DFP%ZSINLA (FA%JPXGEO), DFP%ZAHYBR (0:FA%JPXNIV),       &
     &          DFP%ZBHYBR (0:FA%JPXNIV), DFP%IDATEF (FA%JPLDAT))

      CALL FACIES_MT (FA,                                               &
     &                DFP%CNOMC,  DFP%ITYPTR, DFP%ZSLAPO, DFP%ZCLOPO,   &
     &                DFP%ZSLOPO, DFP%ZCODIL, DFP%ITRONC, DFP%INLATI,   &
     &                DFP%INXLON, DFP%INLOPA, DFP%INOZPA, DFP%ZSINLA,   &
     &                DFP%INIVER, DFP%ZREFER, DFP%ZAHYBR, DFP%ZBHYBR,   &
     &                DFP%LGARD)

      CALL FADIES_MT (FA, KERR, KUNIT, DFP%IDATEF)

      DFP%IULOUT = FA%NULOUT

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUP1',1,ZHOOK_HANDLE)

      END SUBROUTINE

      SUBROUTINE FADUP2 (FA, DFP, KUNIT, KERR)

! Create FA library and re-open the file

      TYPE(FA_COM)                     :: FA
      TYPE(FADUP_PARAMS), INTENT (IN)  :: DFP
      INTEGER,            INTENT (IN)  :: KUNIT
      INTEGER,            INTENT (OUT) :: KERR

      INTEGER :: INBARP, INBARI
      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUP2',0,ZHOOK_HANDLE)

      INBARP = 0
      INBARI = 0

      CALL NEW_FA (FA, KERR,   DFP%IPXTRO, DFP%IPXLAT,                  &
     &             DFP%IPXNIV, DFP%IPNXFA, DFP%IPNXCA)

      CALL FAGIOT_MT (FA,                                               &
     &                DFP%INGRIB, DFP%INBPDG, DFP%INBCSP,               &
     &                DFP%ISTRON, DFP%IPUILA, DFP%IDMOPL)

      CALL FACADE_MT (FA,                                               &
     &                DFP%CNOMC,  DFP%ITYPTR, DFP%ZSLAPO, DFP%ZCLOPO,   &
     &                DFP%ZSLOPO, DFP%ZCODIL, DFP%ITRONC, DFP%INLATI,   &
     &                DFP%INXLON, DFP%INLOPA, DFP%INOZPA, DFP%ZSINLA,   &
     &                DFP%INIVER, DFP%ZREFER, DFP%ZAHYBR, DFP%ZBHYBR,   &
     &                DFP%LGARD)

      IF (DFP%LNOMM) THEN
        CALL FAITOU_MT (FA, KERR, KUNIT, DFP%LNOMM, DFP%CNOMF,          &
     &                  DFP%CSTTU, DFP%LERFA, DFP%LIMST, DFP%INIMES,    &
     &                  INBARP, INBARI, DFP%CNOMC)
      ELSE
        CALL FANOUV_MT (FA, KERR, KUNIT, DFP%LNOMM, DFP%CNOMF,          &
     &                  DFP%CSTTU, DFP%LERFA, DFP%LIMST, DFP%INIMES,    &
     &                  INBARP, INBARI, DFP%CNOMC)
      ENDIF

      CALL FANDAT_MT (FA, KERR, KUNIT, DFP%IDATEF)

      FA%NULOUT = DFP%IULOUT

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUP2',1,ZHOOK_HANDLE)

      END SUBROUTINE

      SUBROUTINE FADUPU1 (DFP, KUNIT)
      USE FA_MOD, ONLY : FA_COM_DEFAULT
      USE LFIMOD, ONLY : LFICOM, NEW_LFI

      TYPE (FADUP_PARAMS), INTENT (OUT) :: DFP
      INTEGER,             INTENT (IN)  :: KUNIT

      INTEGER             :: IERR

      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU1',0,ZHOOK_HANDLE)

      CALL FADUP1 (FA_COM_DEFAULT, DFP, KUNIT, IERR)

      DFP%IPNXFA = 1
      DFP%IPNXCA = 1
      DFP%LNOMM  = .FALSE.
      DFP%LGARD  = .FALSE.

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU1',1,ZHOOK_HANDLE)

      END SUBROUTINE

      SUBROUTINE FADUPU2 (FA, DFP, KUNIT)
      USE LFIMOD, ONLY : NEW_LFI

      TYPE (FA_COM)                    :: FA
      TYPE (FADUP_PARAMS), INTENT (IN) :: DFP
      INTEGER,             INTENT (IN) :: KUNIT

      INTEGER :: IERR

      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU2',0,ZHOOK_HANDLE)

      ALLOCATE (FA%LFI)

      CALL NEW_LFI (FA%LFI, IERR, KPNXFI=1)

      CALL FADUP2 (FA, DFP, KUNIT, IERR)
      FA%LOPENMP = .FALSE.

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU2',1,ZHOOK_HANDLE)

      END SUBROUTINE

      SUBROUTINE FADUPU3 (FA)
      USE LFIMOD, ONLY : FREE_LFI
      USE FA_MOD, ONLY : FREE_FA

      TYPE (FA_COM) :: FA

      INTEGER          :: IERR

      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU3',0,ZHOOK_HANDLE)

      CALL FREE_FA (FA, IERR)
      CALL FREE_LFI (FA%LFI, IERR)
      DEALLOCATE (FA%LFI)
      NULLIFY (FA%LFI)

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU3',1,ZHOOK_HANDLE)

      END SUBROUTINE FADUPU3

      SUBROUTINE FADUPU4 (DFP)

      TYPE (FADUP_PARAMS), INTENT (INOUT) :: DFP

      REAL (KIND=JPRB) :: ZHOOK_HANDLE

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU4',0,ZHOOK_HANDLE)

      DEALLOCATE (DFP%INLOPA, DFP%INOZPA, DFP%ZSINLA,                   &
     &            DFP%ZAHYBR, DFP%ZBHYBR, DFP%IDATEF)

      NULLIFY (DFP%INLOPA, DFP%INOZPA, DFP%ZSINLA,                      &
     &         DFP%ZAHYBR, DFP%ZBHYBR, DFP%IDATEF)

      IF (LHOOK) CALL DR_HOOK ('FADUP_MOD:FADUPU4',1,ZHOOK_HANDLE)

      END SUBROUTINE FADUPU4

      END MODULE
