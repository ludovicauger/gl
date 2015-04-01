!**** *EMISKF_PREP_H*  - PREPARE FORWARD OPERATOR FOR KALMAN FILTER

!     Purpose.
!     --------
!     For internal use in EMISKF_* routines.
!     Constructs H operator for Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *EMISKF_PREP_H (POL, ZENITH, M, N, H, ERR)

!        Explicit arguments :
!        --------------------
!        POL       - polarization (IN)
!        ZENITH    - zenith angle (deg) (IN)
!        M         - size of observation space (IN)
!        N         - size of state space (IN)
!        H         - forward operator (OUT)
!        ERR       - FALSE:success, TRUE:invalid input parameter(s) (OUT)

!        Implicit arguments :
!        --------------------
!        None.

!     Method.
!     -------
!       From input parameters, construct H operator for Kalman Filter.
!       This subroutine should be called prior to calling KFGRID_GET (estimating emissivity
!       from atlas) and KFGRID_UPDATE (updating atlas with dynamic emissivity datum)
!       For examples of usage, see:
!         satrad/emiss/emiskf_estimate_emissivity.F90
!         satrad/emiss/emiskf_update_atlas.F90

!     Externals.
!     ----------
!       EMISKF_MSG

!     Reference.
!     ----------

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!
!     28 Jan 2014  Niels Bormann    Revised Kalman Filter atlas
!
!     ------------------------------------------------------------------


SUBROUTINE EMISKF_PREP_H (POL, ZENITH, M, N, H, ERR)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE YOMANCS, ONLY: RMDI
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

  CHARACTER(LEN=*), INTENT(IN)      :: POL
  REAL (KIND=JPRB), INTENT (IN)     :: ZENITH
  INTEGER (KIND=JPIM), INTENT (IN)  :: M, N
  REAL    (KIND=JPRB), INTENT (OUT) :: H(M,N)
  LOGICAL,             INTENT (OUT) :: ERR

  REAL(KIND=JPRB), PARAMETER  :: DEG2RAD = 2.0_JPRB*ASIN(1.0_JPRB)/180.0_JPRB
  REAL(KIND=JPRB), PARAMETER  :: RATOE=(825000.0_JPRB+6371229._JPRB)/6371229._JPRB

  REAL(KIND=JPRB) :: SCANANG
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('EMISKF_PREP_H',0,ZHOOK_HANDLE)

  ERR = .FALSE.

  H(:,:) = 0.0_JPRB
  SCANANG= ABS(ASIN( SIN(ZENITH*DEG2RAD)/RATOE))
  IF (ABS(ZENITH) < 65.0_JPRB .AND. M==1 .AND. N==5) THEN
    SELECT CASE (TRIM(POL))

      CASE ("qv")

        H(1,1) = 1.0_JPRB
        H(1,2) = (ZENITH/45.0_JPRB)**2 * COS(SCANANG)**2
        H(1,3) = (ZENITH/45.0_JPRB)**4 * COS(SCANANG)**2
        H(1,4) = (ZENITH/45.0_JPRB)**2 * SIN(SCANANG)**2
        H(1,5) = (ZENITH/45.0_JPRB)**4 * SIN(SCANANG)**2
!        H(1,2) = (ABS(ZENITH)/45.0_JPRB)**2_JPIM
!        H(1,3) = (ABS(ZENITH)/45.0_JPRB)**4_JPIM

 
      CASE ("qh")

        H(1,1) = 1.0_JPRB
        H(1,2) = (ZENITH/45.0_JPRB)**2 * SIN(SCANANG)**2
        H(1,3) = (ZENITH/45.0_JPRB)**4 * SIN(SCANANG)**2
        H(1,4) = (ZENITH/45.0_JPRB)**2 * COS(SCANANG)**2
        H(1,5) = (ZENITH/45.0_JPRB)**4 * COS(SCANANG)**2
!        H(1,4) = (ABS(ZENITH)/45.0_JPRB)**2_JPIM
!        H(1,5) = (ABS(ZENITH)/45.0_JPRB)**4_JPIM

      CASE ("v")

        H(1,1) = 1.0_JPRB
        H(1,2) = (ZENITH/45.0_JPRB)**2
        H(1,3) = (ZENITH/45.0_JPRB)**4
 
      CASE ("h")

        H(1,1) = 1.0_JPRB
        H(1,4) = (ZENITH/45.0_JPRB)**2
        H(1,5) = (ZENITH/45.0_JPRB)**4

      CASE DEFAULT

        CALL EMISKF_MSG ('EMISKF_PREP_H(): WARNING: UNSUPPORTED POLARISATION!')
        ERR = .TRUE.

    END SELECT

  ELSE
    ERR = .TRUE.
  ENDIF

  IF (LHOOK) CALL DR_HOOK('EMISKF_PREP_H',1,ZHOOK_HANDLE)

  RETURN

END SUBROUTINE

