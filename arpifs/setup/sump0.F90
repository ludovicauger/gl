subroutine sump0(kulout,kulnam)

!**** *sump0*   - Sets up distributed memory variables - part 0

!     Purpose.
!     --------
!           Define basic distributed memory variables

!**   Interface.
!     ----------
!        *call* *sump0*

!        explicit arguments :
!        --------------------

!        implicit arguments :
!        --------------------

!     method.
!     -------
!        see documentation

!     externals.
!     ----------

!     reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     author.
!     -------
!      MPP Group *ECMWF*
!      original : 95-10-01

!     modifications.
!     --------------
!      A. Bogatchev 03-04-13 : Removing protection of aladin LSPLIT 
!                              after G.R. b-level work
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib  11-May-2007 LSLONDEM=.T. as default
!      Y. Seity      31-Aug-2007 LSYNC_SLCOM LSYNC_TRANS
!      K. Yessad (Jan 2010): remove useless variables.
!      P. Marguinaud 18-May-2010 Add NDISTIO 
!      P. Marguinaud 14-Jun-2010 Add a message about NDISTIO 
!      P. Marguinaud 11-Sep-2012 IO parameters initialization + cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM , JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE MPL_MODULE,ONLY : LTHSAFEMPI
USE YOMCT0   , ONLY : NCONF, NPROC, NPRINTLEV, LFDBOP, LALLOPR, LWRTCFOU, LECMWF
USE YOMMP    , ONLY : NPRCIDS, LSPLIT, LSPLITOUT, NWRTOUT, NSTRIN, NSTROUT, &
 & NFLDIN, NSLPAD, NOUTTYPE, NUMLL, NPSURF, LEQ_REGIONS, NCOMBFLEN, &
 & LSYNC_SLCOM, LSYNC_TRANS, M_BARRINC_DIWRGRID, L_GATHERV_WRGP, LSLDEBUG, &
 & NDISTIO, LWRGRIDALLTOALL, LWRGRIDUNSCRAMBLE, LUSEWRGRIDALL, LWRGRIDOPENMP
USE YOMIO    , ONLY : NPPBUFLEN, NPPFILES, LPPTSF
USE EINT_MOD , ONLY : YRSL, YRAD

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULNAM 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM), EXTERNAL :: iinitfdb_vpp

INTEGER(KIND=JPIM) :: istat, iu

LOGICAL :: llp
LOGICAL :: LSLONDEM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

#include "nampar1.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMP0',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     read NAMPAR1 namelist 
!     --------------------

if(nconf/100 == 1) then
  lsplit=.false.
else
  IF (LWRTCFOU) THEN
    LSPLIT=.FALSE.
  ELSE
    LSPLIT=.TRUE.
  ENDIF
endif
LSLONDEM=.TRUE.
lsplitout=.false.
IF ( lecmwf ) THEN
  leq_regions=.true.
ELSE
  leq_regions=.false.
ENDIF
if(lfdbop) then
  nwrtout=1
else
  nwrtout=nproc
endif
lpptsf=.true.
nslpad=0
nouttype=-1
nfldin=0
if ( lecmwf ) then
  nstrin=1
  nstrout=0
else
  nstrin=nproc
  nstrout=1
endif

! set ncombflen (in words) to a value less than the mailbox size (in bytes).
! recommend ncombflen=VPP_MBX_SIZE*0.9/NREALEN
! e.g. VPP_MBX_SIZE  NCOMBFLEN
!      16,000,000    1,800,000
!      64,000,000    7,200,000

ncombflen=1800000
nppbuflen=100000
nppfiles=0

lsync_slcom=.false.
lsync_trans=.false.
lsldebug=.false.

ndistio=0
lwrgridalltoall=.false.
lwrgridunscramble=.true.
lusewrgridall=.false.
LWRGRIDOPENMP=.FALSE.
call posnam(kulnam,'NAMPAR1')
read(kulnam,nampar1)

NSTRIN = MIN (NSTRIN, NPROC)
IF (NSTRIN <=0) NSTRIN = NPROC

WRITE(KULOUT,'(''LUSEWRGRIDALL = '',L2,'' LWRGRIDUNSCRAMBLE = '',L2,          &
 & '' LWRGRIDALLTOALL = '',L2,'' LWRGRIDOPENMP= '',L2,'' L_GATHERV_WRGP = '', &
 & L2,'' LTHSAFEMPI = '',L2)') LUSEWRGRIDALL, LWRGRIDUNSCRAMBLE,              &
 & LWRGRIDALLTOALL, LWRGRIDOPENMP, L_GATHERV_WRGP, LTHSAFEMPI
WRITE(KULOUT,'(''NDISTIO = '',30I2)') NDISTIO
if (.not. (ndistio(1) >= 0 .and. ndistio(1) <=3)) then
  WRITE(KULOUT,*) "NDISTIO(1) must be either 0, 1, 2 or 3"
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUMP0: ABOR1 CALLED')
endif

WRITE(KULOUT, *) " NDISTIO(1) = ", NDISTIO(1)
IF (NDISTIO(1) == 1) THEN
  WRITE (KULOUT, '(I6," FILES WILL BE CREATED ON OUTPUT")') NSTROUT
  WRITE (KULOUT, *)
ENDIF

! * Test that LSPLIT=.F. when using option LWRTCFOU with DM.
IF (LWRTCFOU.AND.LSPLIT) THEN
  WRITE(KULOUT,'(1X,A,A)') ' SUMP0: when LWRTCFOU=T ,'&
   & ,' LSPLIT must be equal to .FALSE. .'  
  WRITE(KULOUT,'(1X,A)') '        Relaunch job with LSPLIT = .FALSE.'
  CALL FLUSH(KULOUT)
  CALL ABOR1(' SUMP0: ABOR1 CALLED')
ENDIF

YRSL%LSLONDEM=LSLONDEM
YRAD%LSLONDEM=LSLONDEM

if( nouttype > 0) then
  if(nouttype == 2) then
    lfdbop=.true.
  else
    lfdbop=.false.
  endif
else
  if(lfdbop) then
    nouttype=2
    lsplitout=.true.
  else
    nouttype=1
  endif
endif
if(.not.lsplitout) nwrtout=nproc
if( nslpad < 0 ) call abor1(' nslpad must be >=0 ')

!     Initialise FDB if required

if(nproc > 1.and.lfdbop) then
  istat=iinitfdb_vpp('fdb')
  if(istat /= 0) then
    write(0,'(a,i4)') 'error from iinitfdb_vpp ',istat
    call abor1('error from iinitfdb_vpp ')
  endif
endif

!     Print shape and size of arrays allocated in sualmp0
!     this is first possible now when NULOUT (kulout) is defined.

llp = nprintlev >= 1.or. lallopr
iu = kulout
write(iu,*) ' OUTPUT FROM SUMP0'
if(llp)write(iu,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'NUMLL    ',size(numll    ),shape(numll    )
if(llp)write(iu,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'NPSURF   ',size(npsurf   ),shape(npsurf   )
if(llp)write(iu,"(1X,'ARRAY ',A10,' ALLOCATED ',8I8)") 'NPRCIDS  ',size(nprcids  ),shape(nprcids  )

write(iu,'('' NCOMBFLEN  '',I12)') ncombflen
write(iu,'('' LSYNC_SLCOM  '',L2)') lsync_slcom
write(iu,'('' LSYNC_TRANS  '',L2)') lsync_trans
write(iu,'('' YRSL%LSLONDEM = '',L2)')YRSL%LSLONDEM
write(iu,'('' YRAD%LSLONDEM = '',L2)')YRAD%LSLONDEM
write(iu,'('' NOUTTYPE = '',I2,'' NSTRIN = '',I4,'' NSTROUT = '',I4)') &
 & NOUTTYPE,NSTRIN,NSTROUT  
write(iu,'('' NFLDIN = '',I4)') NFLDIN
write(iu,*)' LSPLITOUT = ',LSPLITOUT,' NWRTOUT = ',NWRTOUT
write(iu,*)' L_GATHERV_WRGP = ',L_GATHERV_WRGP,' M_BARRINC_DIWRGIRD = ',M_BARRINC_DIWRGRID
write(iu,'('' LUSEWRGRIDALL  '',L2)') lusewrgridall
write(iu,'('' LWRGRIDALLTOALL  '',L2)') lwrgridalltoall
write(iu,'('' LWRGRIDOPENMP  '',L2)') lwrgridopenmp
write(iu,'('' LWRGRIDUNSCRAMBLE  '',L2)') lwrgridunscramble

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMP0',1,ZHOOK_HANDLE)
end subroutine sump0
