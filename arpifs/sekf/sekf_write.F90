SUBROUTINE SEKF_WRITE(CLWRT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMGEM    ,ONLY : NGPTOT
USE YOMLUN    ,ONLY : NULOUT
USE IOSTREAM_MIX  ,ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_PUT, CLOSE_IOSTREAM, &
    &                 TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST
USE YOMSEKF   ,ONLY : SEKF_INC, SEKF_Q, SEKF_DEBUG_3D, &
    &                 SEKF_A, SEKF_B, SEKF_G, SEKF_J, N_SEKF_CV, &
    &                 NOBS_SEKF_MAX, NANAL, SEKF_F

#ifdef DOC

!**** *SEKF_WRITE*  - write output from the SEKF to grib

!     Purpose.
!     --------
!     (1) generate grib fields for debugging
!     (2) generate B-matrix in grib for cycling
!     (3) generate grib fields for analysed soil moisture

!**   Interface.
!     ----------
!     *CALL* *SEKF_WRITE(CLWRT)

!**   Input parameters:
!     -----------------
!     CLWRT   :  If set to 'SEKF1' create grib files for debugging fields and B matrix,
!                if set to 'SEKF2' create grib files for soil moisture analysis.

!     Explicit arguments :     None
!     --------------------

!     Implicit arguments :     None
!     --------------------

!     Method.
!     -------
!     See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!     ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!     M. Drusch  *ECMWF*

!     Modifications.
!     --------------
!       2008-08-03 - K. Scipal - added debug output for ASCAT data (only first observation in assimilation window is written)

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN = 5), INTENT(IN) :: CLWRT

REAL(KIND=JPRB)    ::  ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: J1, J2, J3, IFIELDS, ILEVELS
INTEGER(KIND=JPIM) :: J_ABFILE, J_GJFILE, JOBS, JNOFILE, JANAFILE
INTEGER(KIND=JPIM), ALLOCATABLE :: IGRIB2D(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVS2D(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZGGP(:,:,:)

TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST):: YL_IOREQUEST

CHARACTER(LEN = 2) :: CJ1,CJ2
CHARACTER(LEN = 3) :: CLLEVT
CHARACTER(LEN =20), ALLOCATABLE :: CLOFILE(:)
CHARACTER(LEN =20), ALLOCATABLE :: C_AFILE(:)
CHARACTER(LEN =20), ALLOCATABLE :: C_BFILE(:)
CHARACTER(LEN =20), ALLOCATABLE :: C_GFILE(:)
CHARACTER(LEN =20), ALLOCATABLE :: C_JFILE(:)
CHARACTER(LEN =20), ALLOCATABLE :: C_ANAFILE(:)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SEKF_WRITE',0,ZHOOK_HANDLE)

!     1.0 Initialize output files  -------------------------------------

CLLEVT = 'SFC'

JOBS = NOBS_SEKF_MAX

IF (CLWRT == 'SEKF1') THEN
  JNOFILE = 24
  J_ABFILE = N_SEKF_CV*N_SEKF_CV
  J_GJFILE = N_SEKF_CV*JOBS
  ALLOCATE(CLOFILE(JNOFILE))
  ALLOCATE(C_AFILE(J_ABFILE))
  ALLOCATE(C_BFILE(J_ABFILE))
  ALLOCATE(C_GFILE(J_GJFILE))
  ALLOCATE(C_JFILE(J_GJFILE))
  CLOFILE(1) = 'sekf_inc_l1.grib'
  CLOFILE(2) = 'sekf_inc_l2.grib'
  CLOFILE(3) = 'sekf_inc_l3.grib'
  CLOFILE(4) = 'sekf_qual.grib'
  CLOFILE(5) = 'sekf_debug_1.grib'
  CLOFILE(6) = 'sekf_debug_2.grib'
  CLOFILE(7) = 'sekf_debug_3.grib'
  CLOFILE(8) = 'sekf_debug_4.grib'
  CLOFILE(9) = 'sekf_debug_5.grib'
  CLOFILE(10)= 'sekf_debug_6.grib'
  CLOFILE(11)= 'sekf_debug_7.grib'
  CLOFILE(12)= 'sekf_debug_8.grib'
  CLOFILE(13)= 'sekf_debug_9.grib'
  CLOFILE(14)= 'sekf_debug_10.grib'
  CLOFILE(15)= 'sekf_debug_11.grib'
  CLOFILE(16)= 'sekf_debug_12.grib'
  CLOFILE(17)= 'sekf_debug_13.grib'
  CLOFILE(18)= 'sekf_debug_14.grib'
  CLOFILE(19)= 'sekf_debug_15.grib'
  CLOFILE(20)= 'sekf_debug_16.grib'
  CLOFILE(21)= 'sekf_debug_17.grib'
  CLOFILE(22)= 'sekf_debug_18.grib'
  CLOFILE(23)= 'sekf_debug_19.grib'
  CLOFILE(24)= 'sekf_debug_20.grib'
  DO J1 = 1, N_SEKF_CV
    DO J2 = 1, N_SEKF_CV
      J3 = N_SEKF_CV * (J1-1) + J2
      WRITE(CJ1,'(i2.2)') J1
      WRITE(CJ2,'(i2.2)') J2
      C_AFILE(J3) = 'A_'//CJ1//CJ2//'.grib'
      C_BFILE(J3) = 'B_'//CJ1//CJ2//'.grib'
    ENDDO
  ENDDO
  DO J1 = 1, N_SEKF_CV
    DO J2 = 1, JOBS
      J3 = JOBS * (J1-1) + J2
      WRITE(CJ1,'(i2.2)') J1
      WRITE(CJ2,'(i2.2)') J2
      C_GFILE(J3) = 'G_'//CJ1//CJ2//'.grib'
    ENDDO
  ENDDO
  DO J1 = 1, JOBS
    DO J2 = 1, N_SEKF_CV
      J3 = N_SEKF_CV * (J1-1) + J2
      WRITE(CJ1,'(i2.2)') J1
      WRITE(CJ2,'(i2.2)') J2
      C_JFILE(J3) = 'J_'//CJ1//CJ2//'.grib'
    ENDDO
  ENDDO
  IFIELDS = 1
  ILEVELS = 1
ELSEIF (CLWRT == 'SEKF2') THEN
  JANAFILE = N_SEKF_CV*NANAL
  ALLOCATE(C_ANAFILE(JANAFILE))
  DO J1 = 1, NANAL
    DO J2 = 1, N_SEKF_CV
      J3 = N_SEKF_CV * (J1-1) + J2
      WRITE(CJ1,'(i2.2)') J1
      WRITE(CJ2,'(i2.2)') J2
      C_ANAFILE(J3) = 'ANA_T'//CJ1//'_L'//CJ2//'.grib'
    ENDDO
  ENDDO
  IFIELDS = 1
  ILEVELS = 1
ENDIF

ALLOCATE(IGRIB2D(IFIELDS))
ALLOCATE(ILEVS2D(ILEVELS))
ALLOCATE(ZGGP(NGPTOT,ILEVELS,1))

!     2.0 Create grib files  -------------------------------------------

IF (CLWRT == 'SEKF1') THEN

!     2.1 Write 1 D fields for debugging

  DO J1 = 1, JNOFILE
    ZGGP(:,:,:)= 0.
    IF (J1 == 1) THEN
      ILEVS2D(1) = 1
      IGRIB2D(1) = 39
      ZGGP(:,1,1) = SEKF_INC(:,1,1)
    ENDIF
    IF (J1 == 2) THEN
      ILEVS2D(1) = 1
      IGRIB2D(1) = 40
      ZGGP(:,1,1) = SEKF_INC(:,2,1)
    ENDIF
    IF (J1 == 3) THEN
      ILEVS2D(1) = 1
      IGRIB2D(1) = 41
      ZGGP(:,1,1) = SEKF_INC(:,3,1)
    ENDIF
    IF (J1 ==  4) THEN
      ILEVS2D(1) = 1
      IGRIB2D(1) = 39
      ZGGP(:,1,1) = SEKF_Q(:,1,1)
    ENDIF
    IF ((J1 >= 5) .AND. (J1 <= 24)) THEN
      ILEVS2D(1) = 1
      IGRIB2D(1) = 39
      ZGGP(:,1,1) = SEKF_DEBUG_3D(:,J1-4,1)
      WRITE(NULOUT,*) ZGGP(:,1,1)
    ENDIF

    CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLOFILE(J1)),CDMODE='w',KIOMASTER=1)
    CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE., &
       & KGRIB2D=IGRIB2D,KLEVS2D=ILEVS2D,CDLEVTYPE=CLLEVT)
    CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGGP)
    CALL CLOSE_IOREQUEST(YL_IOREQUEST)
    CALL CLOSE_IOSTREAM(YL_IOSTREAM)
  ENDDO

!     2.1 Write 1D fields for debugging

  DO J1 = 1, 2
    DO J2 = 1, J_ABFILE

      ZGGP(:,:,:)= 0.
      ILEVS2D(1) = 1
      IGRIB2D(1) = 39
      IF (J1 == 1) THEN
        ZGGP(:,1,1) = SEKF_A(:,J2,1)
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(C_AFILE(J2)),CDMODE='w',KIOMASTER=1)
      ENDIF
      IF (J1 == 2) THEN
        ZGGP(:,1,1) = SEKF_B(:,J2,1)
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(C_BFILE(J2)),CDMODE='w',KIOMASTER=1)
      ENDIF

      CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE., &
         & KGRIB2D=IGRIB2D,KLEVS2D=ILEVS2D,CDLEVTYPE=CLLEVT)
      CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGGP)
      CALL CLOSE_IOREQUEST(YL_IOREQUEST)
      CALL CLOSE_IOSTREAM(YL_IOSTREAM)

    ENDDO
  ENDDO

  DO J1 = 1, 2
    DO J2 = 1, J_GJFILE

      ZGGP(:,:,:)= 0.
      ILEVS2D(1) = 1
      IGRIB2D(1) = 39
      IF (J1 == 1) THEN
        ZGGP(:,1,1) = SEKF_G(:,J2,1)
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(C_GFILE(J2)),CDMODE='w',KIOMASTER=1)
      ENDIF
      IF (J1 == 2) THEN
        ZGGP(:,1,1) = SEKF_J(:,J2,1)
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(C_JFILE(J2)),CDMODE='w',KIOMASTER=1)
      ENDIF

      CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE., &
         & KGRIB2D=IGRIB2D,KLEVS2D=ILEVS2D,CDLEVTYPE=CLLEVT)
      CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGGP)
      CALL CLOSE_IOREQUEST(YL_IOREQUEST)
      CALL CLOSE_IOSTREAM(YL_IOSTREAM)

    ENDDO
  ENDDO

ELSEIF (CLWRT == 'SEKF2') THEN

  DO J1 = 1, NANAL
    DO J2 = 1, N_SEKF_CV

      J3 = N_SEKF_CV * (J1-1) + J2
      ZGGP(:,:,:)= 0.
      ILEVS2D(1) = 1

      IF (J2 == 1) IGRIB2D(1) = 39
      IF (J2 == 2) IGRIB2D(1) = 40
      IF (J2 == 3) IGRIB2D(1) = 41

      ZGGP(:,1,1) = SEKF_F(:,J3,1)
      CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(C_ANAFILE(J3)),CDMODE='w',KIOMASTER=1)
      CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE., &
         & KGRIB2D=IGRIB2D,KLEVS2D=ILEVS2D,CDLEVTYPE=CLLEVT)
      CALL IO_PUT(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGGP)
      CALL CLOSE_IOREQUEST(YL_IOREQUEST)
      CALL CLOSE_IOSTREAM(YL_IOSTREAM)

    ENDDO
  ENDDO

ENDIF

!     N.0 Clean up -----------------------------------------------------

IF (ALLOCATED(CLOFILE)) DEALLOCATE(CLOFILE)
IF (ALLOCATED(C_ANAFILE)) DEALLOCATE(C_ANAFILE)
IF (ALLOCATED(C_AFILE)) DEALLOCATE(C_AFILE)
IF (ALLOCATED(C_BFILE)) DEALLOCATE(C_BFILE)
IF (ALLOCATED(C_GFILE)) DEALLOCATE(C_GFILE)
IF (ALLOCATED(C_JFILE)) DEALLOCATE(C_JFILE)
IF (ALLOCATED(IGRIB2D)) DEALLOCATE(IGRIB2D)
IF (ALLOCATED(ILEVS2D)) DEALLOCATE(ILEVS2D)
IF (ALLOCATED(ZGGP)) DEALLOCATE(ZGGP)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SEKF_WRITE',1,ZHOOK_HANDLE)
END SUBROUTINE SEKF_WRITE
