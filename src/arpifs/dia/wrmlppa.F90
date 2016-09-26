SUBROUTINE WRMLPPA(CDCONF)

!     Purpose.
!     --------
!     Write out the model level fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRMLPPA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!      MPP Group *METEO-FRANCE*
!      Original 96-02-05 (From WRMLPP)

!     Modifications.
!     --------------
!   Modified 01-03-19 S. Ivatek-Sahdan call DIWRSPE -> call DIWRSPE0 
!   Modified 01-03-21 S. Ivatek-Sahdan Add call WRGRIDUA
!   Modified 01-03-22 S. Ivatek-Sahdan bf of mergeing
!   Modified 01-06-25 J. Masek - rescaling of new NH variables
!   R. El Khatib : 01-08-07 Pruning options + wrspeca
!   Modified 01-10-17 P. Marquet: INUMG instead of IFIELD in ZREALG
!   Modified 02-03-08 C. Fischer: rescaling of NH var. moved to wrspeca
!   Modified 02-09-30 P. Smolikova : interface to WRSPECA for d4 in NH
!   O.Spaniel    : 03-04-15 cleaning-added interface wrspeca.h
!   R. El Khatib : 03-04-17 Cleanups
!   K. YESSAD    : 03-07-04 Bugfix for lsprt=true.
!   R. El Khatib : 03-08-08 gfl+get rid of wrspeca dummies since it is called one here
!   R. El Khatib : 03-08-18 Roughness lengths not packed
!   G. Hello : 03-09-19 rescaling of NH var
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   Modified 02-07-17 P. Marquet add VCLIA for aerosol files
!   M.Hamrud      01-Jul-2006 Revised surface fields
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   Y.Seity        11-Jan-2008 Add CDCONF(1:1)='S' for surfex ouput files
!   R. El Khatib : 15-Sep-2008 I/O savings
!   A.Alias      : 07-Aug-2009 Add CDCONF(1:1)='Q' when surfex and hist. ouput files
!   R. El Khatib : 18-Mar-2010 WRGRIDA + barrier
!   P.Marguinaud : 18-May-2010 Use one file / NSTROUT proc (NDISTIO(1)==1)
!   P.Marguinaud : 14-Jan-2011 Use WRGRIDALL & IO server
!   R. El Khatib : 09-Aug-2011 LWRSPEC
!   R. El Khatib : 01-Feb-2012 LLISIO is now an argument of inifaout
!   D. Degrauwe  (Feb 2012): LARPEGEF_WRGP_HIST added
!   P.Marguinaud : Call WRSFX (SURFEX fields) + cleaning
!   P.Marguinaud : 26-Apr-2012 : Temperature & other parameters massage only for 
!                                WRGPA (no need to do that here for WRSPECA
!                                anymore)
!   P.Marguinaud : 11-Sep-2012 : Move all transforms into WRGPA + duplicate FA library :
!                                each thread gets its own copy (this will allow OpenMP on
!                                data compression)
!   P.Marguinaud : 15-May-2013 : Remove LARPEGEF_WRGP_HIST
!   P.Marguinaud : 10-Oct-2013 : Use FACTX
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCFU   , ONLY : LCUMFU
USE YOMCT0   , ONLY : LELAM, LFBDAP, LOBSC1, LOUTPUT, &
 & NCONF
USE YOMCT1   , ONLY : LWRSPEC
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULHWF, NULOUT
USE YOMMP0   , ONLY : MYPROC, LUSEWRGRIDALL
USE YOMOPH   , ONLY : CFNHWF
USE YOMPHY   , ONLY : LMPHYS
USE YOMPPC   , ONLY : LRSUP
USE YOMXFU   , ONLY : LXFU
USE YOM_YGFL , ONLY : YGFL
USE YOMIO_SERV,ONLY : IO_SERV_C001

USE FACTX_MOD, ONLY : FACTX, NEWFACTX, FREEFACTX

USE MFIOOPTS_MOD, ONLY : MFIOOPTS,         &   
                       & MFIOOPTS_GETOPTS

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

CHARACTER(LEN=4):: CLINC

LOGICAL :: LLUSE_IOSERV

LOGICAL :: LLWRSPECA
LOGICAL :: LLWRGRIDA 
LOGICAL :: LLWRGRIDUA
LOGICAL :: LLWRXFU
LOGICAL :: LLWRFU
LOGICAL :: LLWRSFX
TYPE (MFIOOPTS)     :: YLOPTS
TYPE (FACTX)        :: YLFACTX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "wrspeca.intfb.h"
#include "io_serv_log.intfb.h"
#include "wrgridall.intfb.h"
#include "wrgrida.intfb.h"
#include "wrgridua.intfb.h"
#include "wrxfu.intfb.h"
#include "wrfu.intfb.h"
#include "wrsfx.h"
#include "wrmlppa_io_serv.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPPA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.   PREPARATIONS.
!             -------------

IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPA NSTEP=',NSTEP,' CDCONF=',CDCONF

! currently used letters (in CY40): A,D,F,Q,x,y
IF (.NOT. ANY(SPREAD(CDCONF,1,6)==(/'A','D','F','Q','x','y'/))) &
 & CALL ABOR1(' WRMLPPA: wrong value for CDCONF ')

CALL MFIOOPTS_GETOPTS (YLOPTS, IO_SERV_C001)

LLUSE_IOSERV = IO_SERV_C001%NPROC_IO > 0

CALL NEWFACTX (YLFACTX, YLOPTS, CDCONF=CDCONF, CDINC4=CLINC)

IF (LLUSE_IOSERV) THEN

  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrmlppa', 1_JPIM)

  IO_SERV_C001%IDATEF = YLFACTX%IDATEF

ENDIF

LLWRSFX = (CDCONF == 'x' .OR. CDCONF == 'y')

LLWRSPECA = ((CDCONF == 'A').OR.(CDCONF == 'F').OR.(CDCONF == 'D')&
           & .OR.(CDCONF == 'Q')).AND.LWRSPEC

LLWRGRIDA = ((LRSUP.AND.LMPHYS.AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'Q')&
           & .OR.LOBSC1.OR.NCONF == 131).OR.&
           & (LELAM.AND.NCONF /= 601)).AND.(.NOT.(CDCONF == 'x'))

LLWRGRIDUA = (YGFL%NUMGPFLDS > 0).AND.(.NOT.(CDCONF == 'x'))

LLWRXFU = LXFU.AND.LFBDAP.AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'Q') 

LLWRFU = (LCUMFU.AND.LFBDAP.AND.(((CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'Q')&
        & .AND.(NSTEP > 0)))) 

WRITE (NULOUT, '("WRMLPPA: CDCONF = ",A," LLWRSPECA = ",L2," LLWRGRIDA = ",L2, &
                &" LLWRGRIDUA = ",L2," LLWRXFU = ",L2," LLWRFU = ",L2)')       &
                & CDCONF, LLWRSPECA, LLWRGRIDA, LLWRGRIDUA, LLWRXFU, LLWRFU

IF (LLUSE_IOSERV) THEN
  IF (LLWRSFX) THEN
    IF ( CDCONF == 'x' ) THEN
      CALL WRSFX (YLFACTX,0_JPIM)
    ELSEIF ( CDCONF == 'y' ) THEN
      CALL WRSFX (YLFACTX,1_JPIM)
    ELSE
      CALL ABOR1(' WRMLPPA: wrong value for CDCONF in call to WRSFX ')
    ENDIF
  ELSE
    CALL WRMLPPA_IO_SERV (LLWRGRIDA, LLWRGRIDUA, LLWRXFU, LLWRFU, LLWRSPECA)
  ENDIF

ELSE

  IF (LLWRSFX) THEN
    IF ( CDCONF == 'x' ) THEN
      CALL WRSFX (YLFACTX,0_JPIM)
    ELSEIF ( CDCONF == 'y' ) THEN
      CALL WRSFX (YLFACTX,1_JPIM)
    ELSE
      CALL ABOR1(' WRMLPPA: wrong value for CDCONF in call to WRSFX ')
    ENDIF
  ELSEIF (LUSEWRGRIDALL) THEN
    CALL WRGRIDALL (YLFACTX, LLWRFU, LLWRGRIDA, LLWRGRIDUA, LLWRXFU)
  ELSE
    IF (LLWRGRIDA)  CALL WRGRIDA(YLFACTX)
    IF (LLWRGRIDUA) CALL WRGRIDUA(YLFACTX)
    IF (LLWRXFU)    CALL WRXFU(YLFACTX)
    IF (LLWRFU)     CALL WRFU(YLFACTX)
  ENDIF
  
  IF (LLWRSPECA) THEN
    CALL WRSPECA (YLFACTX)
  ENDIF

ENDIF


!     ------------------------------------------------------------------

!*       4.    CLOSE FILES.
!              ------------

CALL FREEFACTX (YLFACTX)

  IF ((MYPROC == 1.AND.NSTEP >= 0).AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'Q')) THEN  
  OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
  REWIND(NULHWF)
  WRITE(NULHWF,'(A4)') CLINC
  CLOSE(UNIT=NULHWF,STATUS='KEEP')
ENDIF

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrmlppa', 2_JPIM)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPPA',1,ZHOOK_HANDLE)

END SUBROUTINE WRMLPPA
