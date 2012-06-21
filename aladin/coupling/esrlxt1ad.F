      SUBROUTINE ESRLXT1AD(CDCONF4,KPROMA,KSTART,KPROF,KFLEV,KGALEF
     & ,PALFA,PGM
     & ,PUT3,PVT3,PTT3,PQT3,PLT3,PIT3,PSPD3,PSVD3,PSVT3,PSPT3
     & ,PVIDT3,PUT3L,PVT3L,PTT3L,PTT3M,PSPD3L,PSPD3M,PSPT3L,PSPT3M
     & ,PUT1,PVT1,PTT1,PQT1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1)

!**** *ESRLXT1AD* - Adjoint of the Coupling of variables at time t1

!     Purpose : Add the contribution of large-scale fields
!     -------   to obtain modified value of state 1 variable with
!               semi-implicit correction.

!** Interface :
!   ----------
!              *CALL* *ESRLXT1AD(....)
!              Explicit arguments :
!              -------------------
!              KPROMA : first dimension of arrays (horizontal)
!              KFLEV  : number of levels
!              KSTART : beginning of loops (full packet)
!              KPROF  : end of loops       (full packet)
!              KGALEF : number of effective alpha functions

!              PALFA  : alpha functions
!    SENSITIVITIES TO LARGE SCALE FIELDS:
!              PUT3      : zonal wind large scale
!              PVT3      : meridional wind large scale
!              PTT3      : temperature large scale
!              PQT3      : humidity large scale
!              PLT3      : liquid water large scale
!              PIT3      : ice          large scale
!              PSPD3     : pressure deparure   (nh dyn) large scale
!              PSVD3     : vertical divergence (nh dyn) large scale
!              PSVT3     : passiv scalars large scale
!              PSPT3     : surface pressure variable large scale
!    Large scale fields for semi-implicit "sensitive" correction:
!              PVIDT3    : divergence
!              PUT3L
!              PVT3L
!              PTT3L
!              PTT3M
!              PSPD3L
!              PSPD3M
!              PSPT3L
!              PSPT3M
!      SENSITIVITIES TO T1 FIELDS:
!              PUT1      : zonal wind time t1
!              PVT1      : meridional wind time t1
!              PTT1      : temperature time t1
!              PQT1      : humidity time t1
!              PLT1      : liquid water time t1
!              PIT1      : ice          time t1
!              PSPD1     : pressure deparure   (nh dyn) time t1
!              PSVD1     : vertical divergence (nh dyn) time t1
!              PSVT1     : passiv scalars time t1
!              PSPT1     : surface pressure variable time t1

!          Implicit arguments :  Dimensions,
!          -------------------   indirect addressing array for alpha
!     Method.
!     ------
!     Externals.
!     ---------
!            ESEIMPLSAD:  semi-implicit correction on large-scale fields
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer CNRM/GMAP
!
!     Modifications.
!     -------------
!        Original : 1998-11-19
!                   after esrlxt1 from cycle AL09
!----------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,LNHDYN
      USE YOMDYN   , ONLY : TDT
      USE YOMDIM   , ONLY : NFPASS   ,LSPL     ,LSPI
      USE YEMBICU  , ONLY : NFALFA

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF4

      REAL PALFA (KPROMA,KGALEF)

      REAL PUT3(KPROMA,KFLEV)
      REAL PVT3(KPROMA,KFLEV)
      REAL PTT3(KPROMA,KFLEV)
      REAL PQT3(KPROMA,KFLEV)
      REAL PLT3(KPROMA,KFLEV)
      REAL PIT3(KPROMA,KFLEV)
      REAL PSPD3(KPROMA,KFLEV)
      REAL PSVD3(KPROMA,KFLEV)
      REAL PSVT3(KPROMA,KFLEV,NFPASS)
      REAL PSPT3(KPROMA)
      REAL PVIDT3(KPROMA,KFLEV)
      REAL PUT3L(KPROMA,KFLEV)
      REAL PVT3L(KPROMA,KFLEV)
      REAL PTT3L(KPROMA,KFLEV)
      REAL PTT3M(KPROMA,KFLEV)
      REAL PSPD3L(KPROMA,KFLEV)
      REAL PSPD3M(KPROMA,KFLEV)
      REAL PSPT3L(KPROMA)
      REAL PSPT3M(KPROMA)

      REAL PUT1(KPROMA,KFLEV)
      REAL PVT1(KPROMA,KFLEV)
      REAL PTT1(KPROMA,KFLEV)
      REAL PQT1(KPROMA,KFLEV)
      REAL PLT1(KPROMA,KFLEV)
      REAL PIT1(KPROMA,KFLEV)
      REAL PSPD1(KPROMA,KFLEV)
      REAL PSVD1(KPROMA,KFLEV)
      REAL PSVT1(KPROMA,KFLEV,NFPASS)
      REAL PSPT1(KPROMA)

      REAL ZUSIC(KPROMA,KFLEV)
      REAL ZVSIC(KPROMA,KFLEV)
      REAL ZTSIC(KPROMA,KFLEV)
      REAL ZPDSIC(KPROMA,KFLEV)
      REAL ZVDSIC(KPROMA,KFLEV)
      REAL ZSPSIC(KPROMA)

      REAL PGM(KPROMA)

!*     MISCELANEOUS INITIALIZATION

      ZUSIC(:,:) = 0.
      ZVSIC(:,:) = 0.
      ZTSIC(:,:) = 0.
      ZPDSIC(:,:) = 0.
      ZVDSIC(:,:) = 0.
      ZSPSIC(:) = 0.

!     POINTERS IN ALPHA FUNCTIONS ARRAYS

      IALFU = MIN(NFALFA(1),KGALEF)
      IALFT = MIN(NFALFA(2),KGALEF)
      IALFQ = MIN(NFALFA(3),KGALEF)
      IALFP = MIN(NFALFA(4),KGALEF)
      IF (LNHDYN) THEN
        IALPD = MIN(NFALFA(5),KGALEF)
        IALVD = MIN(NFALFA(6),KGALEF)
      ENDIF
      IF (LSPL) THEN
        IALFL = IALFQ
      ENDIF
      IF (LSPI) THEN
        IALFI = IALFQ
      ENDIF
      IALFS = IALFQ

!*
!--------------------------------------------------------------------

!--------------------------------------------------------------------
!     2.  COUPLING

      DO JLEV = 1, KFLEV
        DO JROF = KSTART, KPROF
! U-component
          PUT3(JROF,JLEV) =PALFA(JROF,IALFU) * PUT1(JROF,JLEV)
          PUT1(JROF,JLEV) =(1.-PALFA(JROF,IALFU))* PUT1(JROF,JLEV)
! V-component
          PVT3(JROF,JLEV) =PALFA(JROF,IALFU) * PVT1(JROF,JLEV)
          PVT1(JROF,JLEV) =(1.-PALFA(JROF,IALFU))* PVT1(JROF,JLEV)
! Temperature
          PTT3(JROF,JLEV) =PALFA(JROF,IALFT) * PTT1(JROF,JLEV)
          PTT1(JROF,JLEV) =(1.-PALFA(JROF,IALFT))* PTT1(JROF,JLEV)
! Q: specific humidity
          PQT3(JROF,JLEV) =PALFA(JROF,IALFQ) * PQT1(JROF,JLEV)
          PQT1(JROF,JLEV) =(1.-PALFA(JROF,IALFQ))* PQT1(JROF,JLEV)
          IF (LNHDYN) THEN
! Pressure departure
            PSPD3(JROF,JLEV) =PALFA(JROF,IALPD) * PSPD1(JROF,JLEV)
            PSPD1(JROF,JLEV)=(1.-PALFA(JROF,IALPD))* PSPD1(JROF,JLEV)
! Vertical divergence
            PSVD3(JROF,JLEV) =PALFA(JROF,IALVD) * PSVD1(JROF,JLEV)
            PSVD1(JROF,JLEV)=(1.-PALFA(JROF,IALVD))* PSVD1(JROF,JLEV)
          ENDIF
        ENDDO
      ENDDO

! Surface pressure

      DO JROF = KSTART, KPROF
        PSPT3(JROF) =PALFA(JROF,IALFP) * PSPT1(JROF)
        PSPT1(JROF) =(1.-PALFA(JROF,IALFP))* PSPT1(JROF)
      ENDDO

! Liquid water

      IF (LSPL) THEN
        DO JLEV = 1, KFLEV
          DO JROF = KSTART,KPROF
            PLT3(JROF,JLEV) =PALFA(JROF,IALFL) * PLT1(JROF,JLEV)
            PLT1(JROF,JLEV) =(1.-PALFA(JROF,IALFL))* PLT1(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF

! Ice

      IF (LSPI) THEN
        DO JLEV = 1, KFLEV
          DO JROF = KSTART,KPROF
            PIT3(JROF,JLEV) =PALFA(JROF,IALFI) * PIT1(JROF,JLEV)
            PIT1(JROF,JLEV) =(1.-PALFA(JROF,IALFI))* PIT1(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF

! Passive scalars

      DO JFLD = 1, NFPASS
        DO JLEV = 1, KFLEV
          DO JROF = KSTART, KPROF
            PSVT3(JROF,JLEV,JFLD) =PALFA(JROF,IALFS) * 
     &       PSVT1(JROF,JLEV,JFLD)
            PSVT1(JROF,JLEV,JFLD) =(1.-PALFA(JROF,IALFS)) *
     &       PSVT1(JROF,JLEV,JFLD)
          ENDDO
        ENDDO
      ENDDO

!--------------------------------------------------------------------
!     1. SEMI IMPLICIT CORRECTION ON LARGE SCALE FIELDS

      IF(NCONF/100.NE.7.AND.CDCONF4.NE.'N') THEN
!     No semi implicit corection in case of CANARI

        ZDT=TDT

        DO JLEV=1,KFLEV
          DO JPRO=KSTART,KPROF
            ZUSIC(JPRO,JLEV) = PUT3(JPRO,JLEV)
            ZVSIC(JPRO,JLEV) = PVT3(JPRO,JLEV)
            ZTSIC(JPRO,JLEV) = PTT3(JPRO,JLEV)
            IF(LNHDYN) THEN
              ZPDSIC(JPRO,JLEV) = PSPD3(JPRO,JLEV)
              ZVDSIC(JPRO,JLEV) = PSVD3(JPRO,JLEV)
            ENDIF
          ENDDO
        ENDDO

        DO JPRO=KSTART,KPROF
          ZSPSIC(JPRO) = PSPT3(JPRO)
        ENDDO

        CALL ESEIMPLSAD(KPROMA,KSTART,KPROF,ZDT,PGM
     &   ,PUT3 ,PVT3 ,PTT3 ,PSPD3 ,PSVD3
     &   ,PUT3L,PVT3L,PTT3L,PSPD3L,PSPT3L
     &   ,PVIDT3     ,PTT3M,PSPD3M,PSPT3M
     &   ,ZUSIC,ZVSIC,ZTSIC,ZPDSIC,ZVDSIC,ZSPSIC)
!*
      ENDIF

      RETURN
      END SUBROUTINE ESRLXT1AD
