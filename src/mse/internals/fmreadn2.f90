!     ######spl
      SUBROUTINE FMREADN2(HFILEM,HRECFM,HFIPRI,KLENG,KFIELD,KGRID,&
                           KLENCH,HCOMMENT,KRESP)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *FMREADN2* - routine to read a integer 2D array into a "FM"-file
!!
!!    PURPOSE
!!    -------
!
!       The purpose of FMREADN1 is to convert the integer into integer(kind=8)
!     by calling FM_READ without interface module
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!      FM_READ
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      V. MASSON      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     06/08/97
!!      Modification 15/10/97 (V.Masson)    1D and 2D cases
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODD_FMDECLAR
USE MODD_CONF
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*)          ,INTENT(IN) ::HFILEM   ! file name
CHARACTER(LEN=*)          ,INTENT(IN) ::HRECFM   ! name of the article to be written

CHARACTER(LEN=*)          ,INTENT(IN) ::HFIPRI   ! file for prints in FM

INTEGER,                   INTENT(IN) ::KLENG  ! length of the data field
INTEGER, DIMENSION(:,:), &
                           INTENT(OUT)::KFIELD ! array containing the data field
INTEGER,                   INTENT(OUT)::KGRID  ! C-grid indicator (u,v,w,T)
INTEGER,                   INTENT(OUT)::KLENCH ! length of comment string

CHARACTER(LEN=*)     ,INTENT(OUT)::HCOMMENT ! comment string

INTEGER,                   INTENT(OUT)::KRESP  ! return-code if problems araised
!
!*      0.2   Declarations of local variables
!
CHARACTER(LEN=JPXKRK) ::YCOMMENT 
INTEGER(KIND=8), DIMENSION(SIZE(KFIELD,1),SIZE(KFIELD,2)) :: IFIELD
INTEGER                                                   :: ILENG
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FMREADN2',0,ZHOOK_HANDLE)
IF (LPACK .AND. L1D .AND. SIZE(KFIELD,1)==3 .AND. SIZE(KFIELD,2)==3) THEN
  ILENG=SIZE(KFIELD)/9
  CALL FM_READ(HFILEM,HRECFM,HFIPRI,ILENG,IFIELD(2,2),KGRID,KLENCH,YCOMMENT,KRESP)
  IF(KRESP==0) KFIELD(:,:)=SPREAD(SPREAD(IFIELD(2,2),DIM=1,NCOPIES=3),DIM=2,NCOPIES=3)
ELSE IF (LPACK .AND. L2D .AND. SIZE(KFIELD,2)==3) THEN
  ILENG=SIZE(KFIELD)/3
  CALL FM_READ(HFILEM,HRECFM,HFIPRI,ILENG,IFIELD(:,2),KGRID,KLENCH,YCOMMENT,KRESP)
  IF(KRESP==0) KFIELD(:,:)=SPREAD(IFIELD(:,2),DIM=2,NCOPIES=3)
ELSE
  ILENG=SIZE(KFIELD)
  CALL FM_READ(HFILEM,HRECFM,HFIPRI,ILENG,IFIELD,KGRID,KLENCH,YCOMMENT,KRESP)
  IF(KRESP==0) KFIELD(:,:)=IFIELD(:,:)
END IF
IF(KRESP==0) HCOMMENT = YCOMMENT
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('FMREADN2',1,ZHOOK_HANDLE)
END SUBROUTINE FMREADN2
