SUBROUTINE INI2WRFP(CDCONF,LDPADDING,LDYN,LDCOSP,KFIELDS,KFPDOM,KVGRIB,KOFF,YDFLDSC,KMASK)

!**** *INI2WRFP*  - PREPARE TO WRITE OUT THE HORIZONTALLY POST-PROCESSED 
!                   FIELDS TO ARPEGE/ALADIN FILES -FIELD-DEPENDANT VARIABLES

!     PURPOSE.
!     --------
!           To compute variables which depend of the fields themselves, 
!           prior to writing out to post-processed files

!**   INTERFACE.
!     ----------
!       *CALL* *INI2WRFP(...)

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF  : configuration of work
!        LDPADDING : padding domains wider than the model one
!        LDYN    : .TRUE. if dynamic fields ; else physical fields
!        LDCOSP  : .TRUE. if spectral fields ; else gridpoint fields
!        KFIELDS : number of fields
!        KFPDOM  : number of subdomains
!        KVGRIB  : level of GRIB encoding
!        KOFF    : Field offset to get absolute field pointer
!        YDFLDSC : Field descriptors
!        KMASK   : binary mask ; =0 to skip the field (no write out) ; else =1

!        IMPLICIT ARGUMENTS
!        ------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-12-17 from wrhfpsm/dm and wrsfpsm/dm

!     MODIFICATIONS
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      R. El Khatib : 03-05-27 Enable Pressure level below 1000 hPa despite *FA*
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      P.Marguinaud : 10-10-2013 : Add extra arguments
!      P.Marguinaud : 01-10-2013 : Make KMASK optional
!      R. El Khatib 20-Nov-2015 : simplify configuration of work
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : TFP_DYNDS,GFP_PHYDS
USE YOMFPC   , ONLY : RWIDOM
USE YOMFP4L  , ONLY : NFLDFPL  ,NFPSFLDG ,NDOMFPL  ,NINDFPL  ,&
 & LFPSRFL  ,LFPSSRFG ,RLEVFPL  ,RFPSLEVG  
USE PTRFP4   , ONLY : YRQGFP
USE IOFLDDESC_MOD, ONLY : IOFLDDESC

IMPLICIT NONE

CHARACTER         ,INTENT(IN)    :: CDCONF*1
LOGICAL           ,INTENT(IN)    :: LDPADDING
LOGICAL           ,INTENT(IN)    :: LDYN
LOGICAL           ,INTENT(IN)    :: LDCOSP
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPDOM
INTEGER(KIND=JPIM),INTENT(IN)    :: KVGRIB(KFPDOM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
TYPE (IOFLDDESC)  ,INTENT(INOUT) :: YDFLDSC(KFIELDS)
INTEGER(KIND=JPIM),INTENT(OUT),OPTIONAL :: KMASK(KFIELDS,KFPDOM)
!     ZUNIT   : unit for level value that will be written out on files

!     IFLDR  : relative field pointer 
!     IFLDA  : absolute field pointer 
!     JFL    : local field pointer

!     NFPSFLDG : field pointers for concatenated spectral arrays
!     RFPSLEVG : level pointers for concatenated spectral arrays

REAL(KIND=JPRB) :: ZUNIT

INTEGER(KIND=JPIM) :: ID, IFLDA, IFLDR, JD, JFL
INTEGER(KIND=JPIM) :: IIL
INTEGER(KIND=JPIM) :: IMASK(KFIELDS,KFPDOM)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (LHOOK) CALL DR_HOOK('INI2WRFP',0,ZHOOK_HANDLE)


! for now, use KVGRIB(1) only : the same for all domains.
YDFLDSC(:)%NGRIBL = KVGRIB(1)
YDFLDSC(:)%ICPLB  = -1
YDFLDSC(:)%ICPLS  = -1

IF (LDYN) THEN
  YDFLDSC(:)%CPREF=CDCONF
  IF (CDCONF == 'V') THEN
!   Potential vorticity levels are written in deci-PVU :
    ZUNIT=10000000._JPRB
  ELSE
    ZUNIT=1.0_JPRB
  ENDIF
ENDIF

!*       2. SETUP PARAMETERS FOR PACKING AND FIELD NAME CONSTRUCTION
!           --------------------------------------------------------

IMASK(:,:)=0
DO JFL=1,KFIELDS
  IFLDR=KOFF+JFL
  IF (CDCONF=='I') THEN
!   Not ready for upper air physical post-processing
    DO JD=1,YRQGFP%IDOM(IFLDR)
      ID=YRQGFP%IDMP(JD,IFLDR)
      IMASK(JFL,ID)=1
    ENDDO
    IFLDA=YRQGFP%ICOD(IFLDR)
    YDFLDSC(JFL)%JBITS=GFP_PHYDS(IFLDA)%IBITS
    YDFLDSC(JFL)%ILEVG=0
    YDFLDSC(JFL)%CPREF=GFP_PHYDS(IFLDA)%CLNAME(1:4)
    YDFLDSC(JFL)%CSUFF=GFP_PHYDS(IFLDA)%CLNAME(5:)
  ELSEIF(LDCOSP) THEN
    IFLDA=NFPSFLDG(IFLDR)
    YDFLDSC(JFL)%JBITS=TFP_DYNDS(IFLDA)%IBITS
    IMASK(:,:)=1
    IF (LFPSSRFG(IFLDR)) THEN
      YDFLDSC(JFL)%CPREF=TFP_DYNDS(IFLDA)%CLNAME(1:4)
      YDFLDSC(JFL)%ILEVG=0
      YDFLDSC(JFL)%CSUFF=TFP_DYNDS(IFLDA)%CLNAME(5:16)
    ELSE
      YDFLDSC(JFL)%ILEVG=NINT(RFPSLEVG(IFLDR)*ZUNIT)
      YDFLDSC(JFL)%CSUFF=TFP_DYNDS(IFLDA)%CLNAME(1:12)
      SELECT CASE (CDCONF)
      CASE ('P')
!         This enables pressure level below 1000 hPa in spite of *FA* limit.
!         level value is then written on 4 digits instead of 3
        IF (YDFLDSC(JFL)%ILEVG > 100000) THEN
          YDFLDSC(JFL)%CPREF(2:)=' '
          WRITE(YDFLDSC(JFL)%CPREF(2:7),'(I6)') YDFLDSC(JFL)%ILEVG
        ENDIF
      CASE ('K')
!         Iso- surface can be compute either from the bottom (B) or from the top (T)
        YDFLDSC(JFL)%CPREF(2:)=' '
        YDFLDSC(JFL)%CPREF(2:2)='B'
        IF (YDFLDSC(JFL)%ILEVG < 0) THEN
          YDFLDSC(JFL)%CPREF(2:2)='T'
          YDFLDSC(JFL)%ILEVG=-NINT(RFPSLEVG(IFLDR)*ZUNIT)
        ENDIF
      END SELECT
    ENDIF
  ELSE
    DO JD=1,NDOMFPL(IFLDR)
      ID=NINDFPL(JD,IFLDR)
      IMASK(JFL,ID)=1
    ENDDO
    IFLDA=NFLDFPL(IFLDR)
    YDFLDSC(JFL)%JBITS=TFP_DYNDS(IFLDA)%IBITS
    IF (LFPSRFL(IFLDR)) THEN
      YDFLDSC(JFL)%CPREF=TFP_DYNDS(IFLDA)%CLNAME(1:4)
      YDFLDSC(JFL)%ILEVG=0
      YDFLDSC(JFL)%CSUFF=TFP_DYNDS(IFLDA)%CLNAME(5:16)
    ELSE
      YDFLDSC(JFL)%ILEVG=NINT(RLEVFPL(IFLDR)*ZUNIT)
      YDFLDSC(JFL)%CSUFF=TFP_DYNDS(IFLDA)%CLNAME(1:12)
      SELECT CASE (CDCONF)
      CASE ('P')
!         This enables pressure level below 1000 hPa in spite of *FA* limit.
!         level value is then written on 4 digits instead of 3
        IF (YDFLDSC(JFL)%ILEVG > 100000) THEN
          YDFLDSC(JFL)%CPREF(2:)=' '
          WRITE(YDFLDSC(JFL)%CPREF(2:7),'(I6)') YDFLDSC(JFL)%ILEVG
        ENDIF
      CASE ('K')
!         Iso- surface can be computed either from the bottom (B) or from the top (T)
        YDFLDSC(JFL)%CPREF(2:)=' '
        YDFLDSC(JFL)%CPREF(2:2)='B'
        IF (YDFLDSC(JFL)%ILEVG < 0) THEN
          YDFLDSC(JFL)%CPREF(2:2)='T'
          YDFLDSC(JFL)%ILEVG=-NINT(RLEVFPL(IFLDR)*ZUNIT)
        ENDIF
      END SELECT
    ENDIF
! Hollow fields
    DO IIL = 1, SIZE (TFP_DYNDS(IFLDA)%ILEVHOLI)
      IF ((YDFLDSC (JFL)%ILEVG >= TFP_DYNDS(IFLDA)%ILEVHOLI (IIL)) &
  & .AND. (YDFLDSC (JFL)%ILEVG <= TFP_DYNDS(IFLDA)%ILEVHOLF (IIL))) THEN
        YDFLDSC (JFL)%NGRIBL = 4_JPIM
        YDFLDSC (JFL)%ICPLS = TFP_DYNDS(IFLDA)%ICPLSIZE
        YDFLDSC (JFL)%ICPLB = TFP_DYNDS(IFLDA)%ICPLBITS
      ENDIF
    ENDDO
  ENDIF
ENDDO

WHERE (YDFLDSC%ICPLB < 0) 
  YDFLDSC%ICPLB = YDFLDSC%JBITS
ENDWHERE

IF (PRESENT (KMASK )) KMASK = IMASK 

IF (LDPADDING) THEN
  YDFLDSC (:)%XUNDF = RWIDOM
  YDFLDSC (:)%LUNDF = .TRUE.
ENDIF


!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INI2WRFP',1,ZHOOK_HANDLE)
END SUBROUTINE INI2WRFP
