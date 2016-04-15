MODULE GEOPOTENTIAL

      USE PARKIND1

IMPLICIT NONE

INTERFACE PRESTOGP
     MODULE PROCEDURE PRESTOGP_HALF, PRESTOGP_FULL
END INTERFACE


!===================================================================
!
! --- MODULE GEOPOTENTIAL ---
!
!     COMPUTATIONS OF GEOPOTENTIAL HEIGHT
!
!
!     External routines/libraries
!     -----------------------------------------------
!     NONE
!
!
!     Remarks
!     -----------------------------------------------
!     -> PRESTOGP and the others subroutines are
!        adapted from HIRLAM library
!     -> Two distinguished subroutines to compute
!        geopotential at either half levels or full levels
!
!
!     Author
!     -----------------------------------------------
!     KSM - HIRVDA  -- 2000-02-24
!
!
!     Modifications
!     -----------------------------------------------
!     Andrea Storto *met.no* -- 2007-09-17: 
!                          Adptation to CloudSat Code
!
!===================================================================

CONTAINS

      SUBROUTINE PRESTOGP_HALF(FIS,PS,T,Q,FI,AH,BH,NLON,NLAT,NLEV)

      IMPLICIT NONE

      INTEGER(KIND=JPIM),INTENT(IN) ::  NLON,NLAT,NLEV

      REAL(KIND=JPRB),INTENT(IN)   ::  FIS(NLON,NLAT),&
     &                PS(NLON,NLAT),& 
     &            T(NLON,NLAT,NLEV),&
     &            Q(NLON,NLAT,NLEV)
      REAL(KIND=JPRB),INTENT(INOUT)   :: AH(NLEV+1),BH(NLEV+1)

      REAL(KIND=JPRB),INTENT(OUT)   ::  FI(NLON,NLAT,NLEV+1)

      INTEGER(KIND=JPIM)  :: KX,KY,KLEV
      REAL(KIND=JPRB)    :: RAIR,EPSILO,ZTV,ZEPSM1,ZPHP,ZPHM

!     1.0 INITIALIZATION

      EPSILO = 0.622_JPRB
      RAIR   = 287.04_JPRB
      ZEPSM1 = 1.0_JPRB/EPSILO - 1._JPRB

!     Modify first level for geopotential calculation

      AH(1) = AH(2)/4._JPRB
      BH(1) = 0._JPRB

!     2.0 SURFACE VALUE OF GEOPOTENTIAL

      DO KY=1,NLAT
         DO KX=1,NLON
            FI(KX,KY,NLEV+1) = FIS(KX,KY)
         END DO
      END DO

!     3.0   LAYER BY LAYER SUMMATION

      DO KLEV=NLEV,1,-1

        DO KY=1,NLAT
          DO KX=1,NLON

            ZTV=(1._JPRB+ZEPSM1*Q(KX,KY,KLEV))*T(KX,KY,KLEV)
            ZPHP = AH(KLEV+1)  + BH(KLEV+1)*PS(KX,KY)
            ZPHM = AH(KLEV)    + BH(KLEV)  *PS(KX,KY)
            FI(KX,KY,KLEV) = FI(KX,KY,KLEV+1) + LOG(ZPHP/ZPHM)*RAIR*ZTV

          END DO
        END DO

      END DO

      RETURN

      END SUBROUTINE PRESTOGP_HALF

!=====================================

      SUBROUTINE PRESTOGP_FULL(FIS,PS,T,Q,FI,AF,BF,AHL,BHL,NLON,NLAT,NLEV)

      IMPLICIT NONE

      INTEGER(KIND=JPIM),INTENT(IN) ::  NLON,NLAT,NLEV

      REAL(KIND=JPRB),INTENT(IN)   ::  FIS(NLON,NLAT),&
     &                PS(NLON,NLAT),&
     &            T(NLON,NLAT,NLEV),&
     &            Q(NLON,NLAT,NLEV),&
     &           AF(NLEV),BF(NLEV),AHL,BHL

      REAL(KIND=JPRB),INTENT(OUT)  ::  FI(NLON,NLAT,NLEV)

      INTEGER(KIND=JPIM)  :: KX,KY,KLEV
      REAL(KIND=JPRB)    :: RAIR,EPSILO,ZTV,ZEPSM1,ZPHP,ZPHM

!     1.0 INITIALIZATION

      EPSILO = 0.622_JPRB
      RAIR   = 287.04_JPRB
      ZEPSM1 = 1.0_JPRB/EPSILO - 1._JPRB

!     2.0 LAST LEVEL COMPUTATION

      DO KY=1,NLAT
         DO KX=1,NLON
            ZTV=(1._JPRB+ZEPSM1*Q(KX,KY,NLEV))*T(KX,KY,NLEV)
            ZPHP = AHL  + BHL*PS(KX,KY)
            ZPHM = AF(NLEV)    + BF(NLEV)  *PS(KX,KY)
            FI(KX,KY,NLEV) = FIS(KX,KY) + LOG(ZPHP/ZPHM)*RAIR*ZTV
         END DO
      END DO

!     3.0   LAYER BY LAYER SUMMATION

      DO KLEV=NLEV-1,1,-1

        DO KY=1,NLAT
          DO KX=1,NLON

            ZTV=(1._JPRB+ZEPSM1*Q(KX,KY,KLEV))*T(KX,KY,KLEV)
            ZPHP = AF(KLEV+1)  + BF(KLEV+1)*PS(KX,KY)
            ZPHM = AF(KLEV)    + BF(KLEV)  *PS(KX,KY)
            FI(KX,KY,KLEV) = FI(KX,KY,KLEV+1) + LOG(ZPHP/ZPHM)*RAIR*ZTV

          END DO
        END DO

      END DO

      RETURN

      END SUBROUTINE PRESTOGP_FULL

!=====================================

      SUBROUTINE GPTOPRES(FIS,PS,T,Q,FI,PRES,&
                    & AHL,BHL,NLON,NLAT,NLEV,LDO)

      IMPLICIT NONE

      INTEGER(KIND=JPIM),INTENT(IN) ::  NLON,NLAT
      INTEGER(KIND=JPIM),INTENT(IN) ::  NLEV

      REAL(KIND=JPRB),INTENT(IN)   ::  FIS(NLON,NLAT),&
     &                PS(NLON,NLAT),&
     &            T(NLON,NLAT,NLEV),&
     &            Q(NLON,NLAT,NLEV),&
     &            AHL,BHL

      REAL(KIND=JPRB),INTENT(IN)  ::  FI(NLEV,NLON,NLAT)
      REAL(KIND=JPRB),INTENT(OUT) :: PRES(NLON,NLAT,NLEV)

      LOGICAL,INTENT(IN) :: LDO(NLON,NLAT)
      LOGICAL :: LFIRST

      INTEGER(KIND=JPIM)  :: KX,KY
      INTEGER(KIND=JPIM)   :: KLEV,KFIRST
      REAL(KIND=JPRB)     :: RAIR,EPSILO,ZTV,ZEPSM1,ZPHP,ZPHM,&
                             & ZPT1,ZSTG

!     1.0 INITIALIZATION

      EPSILO = 0.622_JPRB
      RAIR   = 287.04_JPRB
      ZEPSM1 = 1.0_JPRB/EPSILO - 1._JPRB
      ZSTG   = 9.80665_JPRB

!     2.0 LAST LEVEL COMPUTATION

      DO KY=1,NLAT
         DO KX=1,NLON

          IF ( LDO(KX,KY) ) THEN

           LFIRST=.FALSE.
           KFIRST=NLEV

           DO WHILE(.NOT. LFIRST)
            IF(FI(KFIRST,KX,KY) .GT. 0._JPRB ) THEN
              LFIRST=.TRUE.
            ELSE
              PRES(KX,KY,KFIRST) = -999.0_JPRB
              KFIRST=KFIRST-1
            ENDIF
           ENDDO
                    

           IF(Q(KX,KY,KFIRST) .GT. 0._JPRB .AND. &
            & T(KX,KY,KFIRST) .GT. 0._JPRB ) THEN

            ZTV=(1._JPRB+ZEPSM1*Q(KX,KY,KFIRST))*T(KX,KY,KFIRST)
            ZPHP = AHL  + BHL*PS(KX,KY)
            ZPT1 = ( FI(KFIRST,KX,KY)*ZSTG - FIS(KX,KY)*ZSTG ) / (RAIR*ZTV)
            PRES(KX,KY,KFIRST) = ZPHP / EXP(ZPT1)

           ENDIF

!     3.0   LAYER BY LAYER SUMMATION

      DO KLEV=KFIRST-1,1,-1

           IF(Q(KX,KY,KLEV) .GT. 0._JPRB .AND. &
            & T(KX,KY,KLEV) .GT. 0._JPRB ) THEN

            ZTV=(1._JPRB+ZEPSM1*Q(KX,KY,KLEV))*T(KX,KY,KLEV)
            ZPT1 = ( FI(KLEV,KX,KY) - FI(KLEV+1,KX,KY) )*ZSTG / (RAIR*ZTV)
            PRES(KX,KY,KLEV) = PRES(KX,KY,KLEV+1) / EXP(ZPT1)
           ENDIF

      END DO

           ENDIF
          ENDDO
        ENDDO

      RETURN

      END SUBROUTINE GPTOPRES

END MODULE GEOPOTENTIAL
