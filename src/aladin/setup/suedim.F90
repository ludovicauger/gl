SUBROUTINE SUEDIM(KSEFRE,KSPECG)

!**** *SUEDIM * - Setting up of the dimensioning of the Aladin model

!     Purpose.
!     --------
!           Initialization of YEMDIM, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUEDIM*

!        Explicit arguments :
!        --------------------

!          KSEFRE : number of degrees of freedom in the spectral space
!          KSPECG : number of complex spectral coefficients

!        Implicit arguments :
!        --------------------
!           Module YEMDIM

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24

!     Modifications.
!     --------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      C.Moussy    : 03-10-06 Cleaning NG?D? variables after introduction gfl structure
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-08-05 Call ELLIPS and save limits in YEMDIM
!      R. Brozkova  : 05-07-19 Coupling of "X" part of divergence (NH)
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      D. Degrauwe  : Feb 2012 alternative extension zone (E')
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namekists and functions
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMDIM   , ONLY : NISMAX   ,NISNAX   ,NSECPLG  ,NBZONY   ,NBZONX   ,NEDOM, &
 & NBIPINCIX, NBIPINCIY, LBIPINCI, NNOEXTZX, NNOEXTZY
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NMSMAX   ,NSMAX
USE YEMDIM   , ONLY : NNOEXTZX ,NNOEXTZY
USE YOMCT0   , ONLY : LFPART2  ,LALLOPR
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMARG   , ONLY : NULIM    ,NSUPERSEDE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(OUT) :: KSEFRE
INTEGER(KIND=JPIM), INTENT(OUT) :: KSPECG

INTEGER(KIND=JPIM) :: IAL1, IAL2, JM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=35) :: CLFMT='(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

#include "nemdim.nam.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDIM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES AND MODIFY THEM.
!           -----------------------------------

!*       1.1 SET DEFAULT VALUES.

IF (NSUPERSEDE==1.OR.LFPART2) THEN
  NBZONL=NULIM(7)
  NBZONG=NULIM(8)
  NEDOM=NULIM(2) 
ELSE
  NBZONY=8
  NBZONX=8
  NEDOM  = 1
ENDIF

! part of biperiodization inside C+I zone (for avoiding SL truncation)
NBIPINCIX=0
NBIPINCIY=0
NNOEXTZX=0
NNOEXTZY=0

!*       1.2 READ NAMELIST.

CALL POSNAM(NULNAM,'NEMDIM')
READ(NULNAM,NEMDIM)

!*        1.3 MODIFY DEFAULT VALUES WITH VALUES COMPUTED IN SUARG

IF (NSUPERSEDE==1.OR.LFPART2) THEN
  IF (NBZONL /= NULIM(7)) THEN
    NBZONL=NULIM(7)
    WRITE(NULERR,*) 'NBZONL OVERWRITTEN BY VALUES COMPUTED IN SUARG'
  ENDIF
  IF (NBZONG /= NULIM(8)) THEN
    NBZONG=NULIM(8)
    WRITE(NULERR,*) 'NBZONG OVERWRITTEN BY VALUES COMPUTED IN SUARG'
  ENDIF
  IF (NEDOM /= NULIM(2)) THEN
    NEDOM=NULIM(2)
    WRITE(NULERR,*) 'NEDOM OVERWRITTEN BY VALUES COMPUTED IN SUARG'
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2. Initialize dimensioning.
!           ------------------------

ALLOCATE(NISMAX(0:NSMAX))
IF (LALLOPR) WRITE(NULOUT,CLFMT) 'NISMAX   ',SIZE(NISMAX ),SHAPE(NISMAX )
ALLOCATE(NISNAX(0:NMSMAX))
IF (LALLOPR) WRITE(NULOUT,CLFMT) 'NISNAX   ',SIZE(NISNAX ),SHAPE(NISNAX )

IF (NSUPERSEDE==1.OR.LFPART2) THEN
! Let's call ellips here, but it should rather be guessed by the input file !
  CALL ELLIPS(NSMAX,NMSMAX,NISNAX,NISMAX)
ELSE
  CALL ELLIPS(NSMAX,NMSMAX,NISNAX,NISMAX)
ENDIF

KSEFRE=0
DO JM=0,NMSMAX
  KSEFRE=KSEFRE+4*(NISNAX(JM)+1)
ENDDO
KSPECG  = KSEFRE/2
NSECPLG = KSEFRE/4

! (Boyd) business of bip in C+I
LBIPINCI=NBIPINCIX>0.OR.NBIPINCIY>0
IF (LBIPINCI) THEN
  NBZONX=NBZONX+NBIPINCIX
  NBZONY=NBZONY+NBIPINCIY
ENDIF
WRITE(NULOUT,*) ' NBIPINCIX = ',NBIPINCIX,' NBIPINXIY = ',NBIPINCIY

!     ------------------------------------------------------------------

!*       3. Check for aliasing
!           ------------------

IAL1=3*NSMAX+1-NDGLG-NNOEXTZY
IAL2=3*NMSMAX+1-NDLON-NNOEXTZX
IF(IAL1 > 0.OR.IAL2 > 0) THEN
  WRITE(UNIT=NULOUT,FMT='('' ******** ALIASING IN THE ALADIN ********** '')')  
ENDIF

!     ------------------------------------------------------------------

!*       4. Prints
!           ------

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' == SUEDIM == '
WRITE(NULOUT,'('' DIMENSIONING OF ALADIN'')')
WRITE(NULOUT,'('' NMSMAX ='',I6,'' NSECPLG='',I6)') NMSMAX,NSECPLG  
WRITE(NULOUT,'('' NBZONY ='',I6,'' NBZONX ='',I6)') NBZONY,NBZONX
WRITE(NULOUT,*) " Width of E' zone (extension zone not in grid-point)"
WRITE(NULOUT,*) ' NNOEXTZX = ',NNOEXTZX,' NNOEXTZY = ',NNOEXTZY
WRITE(NULOUT,*) ' '

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUEDIM
