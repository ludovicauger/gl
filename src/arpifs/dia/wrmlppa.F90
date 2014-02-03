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
!   M. Hortal : 29-Apr-2013 : Application of boundary conditions in spectral
!          space in case of no extension zone in grid-point space
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCFU   , ONLY : LCUMFU
USE YOMCT0   , ONLY : LELAM    ,LFBDAP   ,LOBSC1   ,LOUTPUT ,LSPRT    , &
 & LNHDYN   ,NCONF   ,NPROC, LARPEGEF_WRGP_HIST
USE YOMDYNA  , ONLY : LNHX     ,LRWSDLR
USE YOMCT1   , ONLY : LRFILAF, LWRSPEC
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2
USE YOMLUN   , ONLY : NULHWF   ,NULOUT  
USE YOMMP    , ONLY : MYPROC   ,NDISTIO, LUSEWRGRIDALL
USE YOMOP    , ONLY : CFNHWF
USE YOMPHY   , ONLY : LMPHYS
USE YOMPPC   , ONLY : LRSUP
USE YOMSP    , ONLY : SPSPD    ,SPSVD    ,SPNHX    ,SPT      ,SPSP 
USE YOMSPBD  , ONLY : LPREPSPBDC
USE YOMXFU   , ONLY : LXFU
USE YOM_YGFL , ONLY : YGFL
USE YOMIO_SERV, ONLY : IO_SERV_C001

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

CHARACTER(LEN=4):: CLINC

REAL(KIND=JPRB), ALLOCATABLE :: ZSPT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPSPD(:,:),ZSPSVD(:,:),ZSPSP(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPNHX(:,:)

INTEGER(KIND=JPIM) :: IUNTIN, IREP
LOGICAL :: LLISIO
LOGICAL :: LLUSE_IOSERV

LOGICAL :: LLWRSPECA
LOGICAL :: LLWRGRIDA 
LOGICAL :: LLWRGRIDUA
LOGICAL :: LLWRXFU
LOGICAL :: LLWRFU
LOGICAL :: LLWRSFX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "especrt.intfb.h"
#include "inifaout.intfb.h"
#include "specrt.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "wrspeca.intfb.h"
#include "io_serv_log.intfb.h"
#include "wrgridall.intfb.h"
#include "wrgrida.intfb.h"
#include "wrgridua.intfb.h"
#include "wrxfu.intfb.h"
#include "wrfu.intfb.h"
#include "wrgpa.intfb.h"
#include "wrsfx.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPPA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.   PREPARATIONS.
!             -------------

IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPA NSTEP=',NSTEP

LLUSE_IOSERV = IO_SERV_C001%NPROC_IO > 0

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrmlppa', 1_JPIM)
  LLISIO = .FALSE.
  CALL INIFAOUT(CDCONF,LDINFOONLY=.TRUE.,&
               &KDATEF=IO_SERV_C001%IDATEF)
ELSE
  CALL INIFAOUT(CDCONF,CLINC,IUNTIN,LDISIOPROC=LLISIO)
ENDIF

LLWRSFX = (CDCONF == 'x')

LLWRSPECA = ((CDCONF == 'A').OR.(CDCONF == 'F').OR.(CDCONF == 'D')&
           & .OR.(CDCONF == 'J').OR.(CDCONF == 'Q')).AND.LWRSPEC

LLWRGRIDA = ((LRSUP.AND.LMPHYS.AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'P'.OR.&
           & CDCONF == 'X'.OR.CDCONF == 'Q').OR.LOBSC1.OR.NCONF == 131).OR.&
           & (LELAM.AND.NCONF /= 601)).AND.(.NOT.(CDCONF == 'x'))

LLWRGRIDUA = (YGFL%NUMGPFLDS > 0).AND.(.NOT.(CDCONF == 'x'))

LLWRXFU = LXFU.AND.LFBDAP.AND.(CDCONF == 'A'.OR.CDCONF == 'F'&
         & .OR.CDCONF == 'X'.OR.CDCONF == 'Q') 

LLWRFU = (LCUMFU.AND.LFBDAP.AND.(((CDCONF == 'A'.OR.CDCONF == 'F'&
        & .OR.CDCONF == 'Q').AND.(NSTEP > 0)).OR.(CDCONF == 'G'))) 

!     ------------------------------------------------------------

!        2.    SPECTRAL FIELDS
!              ---------------

IF (LLWRSPECA) THEN  

  IF (LARPEGEF_WRGP_HIST) THEN

!        2.1    COMPUTE T FROM RT AND Q

! * "Tv" is saved in ZSPT;
!   one then computes "T" from "Tv" and "q" and fills SPT with "T".
    IF (LSPRT .AND..NOT.LPREPSPBDC) THEN
      ALLOCATE(ZSPT(NFLSUR,NSPEC2))
      ZSPT(1:NFLSUR,1:NSPEC2)=SPT(1:NFLSUR,1:NSPEC2)
      IF (LELAM) THEN
        CALL ESPECRT(1)
      ELSE
        CALL SPECRT(1)
      ENDIF
    ENDIF

!       2.2     COMPUTE PD,VD

    IF (LNHDYN .AND..NOT.LPREPSPBDC) THEN
      IF (LRWSDLR) ALLOCATE(ZSPSP(NSPEC2))
      ALLOCATE(ZSPSPD(NFLSUR,NSPEC2))
      ALLOCATE(ZSPSVD(NFLSUR,NSPEC2))
      IF (LNHX) ALLOCATE(ZSPNHX(NFLSUR,NSPEC2))
 
!   copy to avoid overwriting
      IF (LRWSDLR) ZSPSP(:)=SPSP(:)
      ZSPSPD(:,:)=SPSPD(:,:)
      ZSPSVD(:,:)=SPSVD(:,:)
      IF (LNHX) ZSPNHX(:,:)=SPNHX(:,:)
    
!   scaling
      CALL SPNH_CONV_NHVAR(.TRUE.)
      IF (LRWSDLR) CALL SPNH_CONV_PRHS(.TRUE.)
    ENDIF

!       2.3     WRITE OUT SPECTRAL DATA

    CALL WRGPA(IUNTIN)

!       1.4    RESTORE Tv IN SPECTRAL ARRAYS

    IF (LSPRT .AND..NOT.LPREPSPBDC) THEN
      SPT(1:NFLSUR,1:NSPEC2)=ZSPT(1:NFLSUR,1:NSPEC2)
      DEALLOCATE(ZSPT)
    ENDIF

!       2.4    RESTORE NH MODEL VARIABLES IN SPECTRAL ARRAYS

    IF (LNHDYN .AND..NOT.LPREPSPBDC) THEN
      IF (LRWSDLR) SPSP(:)=ZSPSP(:)
      SPSPD(:,:)=ZSPSPD(:,:)
      SPSVD(:,:)=ZSPSVD(:,:)
      IF (LNHX) SPNHX(:,:)=ZSPNHX(:,:)
    
      IF (LRWSDLR) DEALLOCATE(ZSPSP) 
      DEALLOCATE(ZSPSPD)
      DEALLOCATE(ZSPSVD)
      IF (LNHX) DEALLOCATE(ZSPNHX)
    ENDIF

  ELSE
    CALL WRSPECA(IUNTIN)
  ENDIF

ENDIF

!     ------------------------------------------------------------

!        3.    GRIDPOINT FIELDS
!              ----------------
IF (LUSEWRGRIDALL) THEN

  CALL WRGRIDALL (IUNTIN, LLWRFU, LLWRGRIDA, LLWRGRIDUA, LLWRXFU)

ELSE

  IF (LLWRGRIDA)  CALL WRGRIDA(IUNTIN)
  IF (LLWRGRIDUA) CALL WRGRIDUA(IUNTIN)
  IF (LLWRXFU)    CALL WRXFU(IUNTIN)
  IF (LLWRFU)     CALL WRFU(IUNTIN)
  IF (LLWRSFX)    CALL WRSFX(IUNTIN)

ENDIF

!     ------------------------------------------------------------------

!*       4.    CLOSE FILES.
!              ------------

IF (LLISIO) THEN
  IF ((NDISTIO(1) == 1) .OR. ((NDISTIO(1) /= 2) .AND. (MYPROC == 1))) THEN
    IF (LRFILAF) THEN
      CALL LFILAF(IREP,IUNTIN,.FALSE.)
    ENDIF
    CALL FAIRME(IREP,IUNTIN,'KEEP')
    IF ((MYPROC == 1.AND.NSTEP >= 0).AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.&
       & CDCONF == 'P'.OR.CDCONF == 'X'.OR.CDCONF == 'Q')) THEN  
      OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
      REWIND(NULHWF)
      WRITE(NULHWF,'(A4)') CLINC
      CLOSE(UNIT=NULHWF,STATUS='KEEP')
    ENDIF
  ELSE
    CALL FAIRNO(IREP,IUNTIN,'DELETE')
  ENDIF
ENDIF

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrmlppa', 2_JPIM)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPPA',1,ZHOOK_HANDLE)
END SUBROUTINE WRMLPPA
