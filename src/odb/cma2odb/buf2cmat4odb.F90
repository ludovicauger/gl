SUBROUTINE BUF2CMAT4ODB(KBTYP,KBSUBT,KSTYPE,KOBTYP,KCDTYP)

!**** SUBROUTINE BUF2CMAT4ODB - CONVERT BUFR TYPE AND SUBTYPE TO CMA
!                           OBS. AND CODE TYPE

!        D. VASILJEVIC   ECMWF     21/09/1994
!        S. SAARINEN     ECMWF     07/05/2002  : station type added
!        S. SAARINEN     ECMWF     26/08/2005  : CALL BUF2CMAT ==> CALL BUF2CMAT_NEW(0,...

!     PURPOSE
!     -------

!        CONVERT BUFR TYPE AND SUBTYPE TO CMA OBS. AND CODE TYPE

!**   INTERFACE
!     ---------

!        CALL BUF2CMAT4ODB(KBTYP,KBSUBT,KSTYPE,KOBTYP,KCDTYP)

!     WHERE:
!           KBTYP  = INPUT BUFR TYPE
!           KBSUBT = INPUT BUFR SUBTYPE
!           KSTYPE = INPUT STATION TYPE
!           KOBTYP = CMA OBS. TYPE
!           KCDTYP = CMA CODE TYPE

!        BUF2CMAT4ODB IS CALLED BY SUBROUTINE UPDATE_OBSDB FROM ODB
!        WHICH THEN FURTHER CALLS THE BUF2CMAT_NEW

!     METHOD
!     ------

!        KBTYP AND KBSUBT ARE TAKEN FROM NSEC1(6) AND NSEC1(7) (NOT
!     NKEY). ALL KNOWN COMBINATIONS ARE MAPPED ONTO THE CORRESPONDING
!     VALUES OF CMA.
!        IF THE INPUT BUFR TYPE AND SUBTYPE ARE NOT KNOWN, THE PROGRAM
!     TERMINATES WITH AN ERROR MESSAGE.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCOCTP , ONLY : NSYNOP
USE YOMBOCTP , ONLY : NBOTLSUR

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM), INTENT(IN)  :: KBTYP
INTEGER(KIND=JPIM), INTENT(IN)  :: KBSUBT
INTEGER(KIND=JPIM), INTENT(IN)  :: KSTYPE
INTEGER(KIND=JPIM), INTENT(OUT) :: KCDTYP
INTEGER(KIND=JPIM), INTENT(OUT) :: KOBTYP

INTEGER(KIND=JPIM) :: IBSUBT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('BUF2CMAT4ODB',0,ZHOOK_HANDLE)
IBSUBT = KBSUBT

!*       0.             LAND SURFACE DATA
!                       -----------------

!new subtype      station_subtype@hdr     subtype

!    5                    0                   3
!    5                    1                   1
!    6                    0                   3
!    6                    1                   1
!    7                    0                   3
!    7                    1                   1
!    8                    0                   3
!    8                    1                   1

!   16                    0                   3
!   16                    1                   1
!   17                    0                   3
!   17                    1                   1
!   18                    0                   3
!   18                    1                   1


IF(KBTYP == NBOTLSUR)               THEN
  KOBTYP = NSYNOP

  IF (IBSUBT ==  5 .or. &
     & IBSUBT ==  6 .or. IBSUBT ==  7 .or. IBSUBT ==  8 .or. &
     & IBSUBT == 16 .or. IBSUBT == 17 .or. IBSUBT == 18) THEN 
    IF (KSTYPE == 0) THEN
      IBSUBT = 3
    ELSEIF (KSTYPE == 1) THEN
      IBSUBT = 1
    ENDIF
  ENDIF  
ENDIF

CALL BUF2CMAT_NEW(0,KBTYP,IBSUBT,KOBTYP,KCDTYP) ! From OBSPROC
IF (LHOOK) CALL DR_HOOK('BUF2CMAT4ODB',1,ZHOOK_HANDLE)

END SUBROUTINE BUF2CMAT4ODB
