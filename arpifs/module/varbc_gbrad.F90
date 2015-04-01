MODULE VARBC_GBRAD
!-----------------------------------------------------------------------------------------
!   VARBC_GBRAD - Module for variational bias correction (ground-based radar data)

!   Purpose. 
!   --------
!   Data structures and controls for variational bias correction (ground-based radar data)

!   Authors.
!   --------
!   Dick Dee (ECMWF)

!   Original    2008/10/01

!   Modifications.
!   --------------
!   Philippe Lopez  ECMWF  2010/09/17  Version for ground-based radar precipitation data.
!   Paul Poli       ECMWF  2011/03/03  Specify quality control parameters, GBRAD-only coldstart
!-----------------------------------------------------------------------------------------

USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : LHOOK, DR_HOOK
USE yomlun  , ONLY : NULOUT, NULNAM
USE yomancs , ONLY : RMDI 
USE varbc_pred, ONLY: NPREDCS_GBRAD, NQCPARMS
USE varbc_table, ONLY: CSTART_ZERO

USE yomdb

IMPLICIT NONE

SAVE

PRIVATE
PUBLIC lbc_gbrad, lcoldstart_gbrad
PUBLIC varbc_gbrad_config, varbc_gbrad_groups
PUBLIC varbc_gbrad_varbcix, varbc_gbrad_pred
PUBLIC varbc_gbrad_min, varbc_gbrad_groupdescr
PUBLIC lbc_NEXRAD, lbc_OPERA

INTERFACE varbc_gbrad_config
  MODULE PROCEDURE config
END INTERFACE varbc_gbrad_config

INTERFACE varbc_gbrad_groups
  MODULE PROCEDURE find_groups
END INTERFACE varbc_gbrad_groups

INTERFACE varbc_gbrad_groupdescr
  MODULE PROCEDURE groupdescr
END INTERFACE varbc_gbrad_groupdescr

INTERFACE varbc_gbrad_pred
  MODULE PROCEDURE get_predictors
END INTERFACE varbc_gbrad_pred

INTERFACE varbc_gbrad_varbcix
  MODULE PROCEDURE set_varbcix
END INTERFACE varbc_gbrad_varbcix

INTERFACE varbc_gbrad_min
  MODULE PROCEDURE get_min
END INTERFACE varbc_gbrad_min

CHARACTER(LEN=*), PARAMETER :: modname = 'VarBC_GBRAD'

INTEGER(KIND=JPIM), PARAMETER :: jpmxnp = SIZE(NPREDCS_GBRAD) ! max number of parameters per group
INTEGER(KIND=JPIM), PARAMETER :: jpmxnqc = NQCPARMS ! max number of quality control parameters

! Table for settings by sensor/channel
! ------------------------------------
TYPE type_config
  CHARACTER(LEN=20)  :: name              ! name of radar rain composite
  INTEGER(KIND=JPIM) :: nparam            ! number of parameters
  INTEGER(KIND=JPIM) :: npredcs(jpmxnp)   ! list of predictors
  LOGICAL            :: llconst(jpmxnp)   ! flags for constant parameters
  REAL(KIND=JPRB)    :: zparams(jpmxnp)   ! a priori parameter values
  REAL(KIND=JPRB)    :: dfgdep            ! histogram range, for estimating the mode
  REAL(KIND=JPRB)    :: qcparms(jpmxnqc)  ! quality control parameters
  INTEGER(KIND=JPIM) :: ncstart           ! cold start option
  INTEGER(KIND=JPIM) :: nbgstdv           ! eqv #obs for background constraint
  INTEGER(KIND=JPIM) :: nbufrid           ! bufr type of given radar composite
  CHARACTER(LEN=8)   :: compoid           ! radar composite name
  LOGICAL            :: lreset            ! flag to reset parameters
  LOGICAL            :: llmode            ! flag for mode correction
END TYPE type_config

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
TYPE(type_config)  :: yconfig(2)
LOGICAL            :: lbc_gbrad, lcoldstart_gbrad
LOGICAL            :: lbc_NEXRAD, lbc_OPERA
INTEGER(KIND=JPIM) :: nbg_NEXRAD, nbg_OPERA
INTEGER(KIND=JPIM) :: nbg_NEXRAD_min, nbg_OPERA_min  ! Minimum eqv #obs for background constraint
LOGICAL            :: lconst             ! Keep all VarBC parameters fixed
LOGICAL            :: lmode              ! Correct pdf mode rather than mean
INTEGER(KIND=JPIM) :: nhresol            ! resolution of 4D-Var trajectories
INTEGER(KIND=JPIM) :: ncstart_gbrad     ! Global cold start configuration

NAMELIST /NAMVARBC_GBRAD/ yconfig, &
                      & lbc_gbrad, &
                      & lcoldstart_gbrad, &
                      & lbc_NEXRAD, lbc_OPERA, &
                      & nbg_NEXRAD, nbg_OPERA, &
                      & nbg_NEXRAD_min, nbg_OPERA_min, &
                      & lconst, lmode, nhresol ,&
                      & ncstart_gbrad 
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE config

!-----------------------------------------------------------------------
!   config - Configure ground-based radar VarBC

!   Interface.
!   ----------
!   CALL config

!   Authors.
!   --------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!--------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: is, ic
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (config)'

IF (lhook) CALL dr_hook('VarBC_gbrad:config',0,zhook_handle)

WRITE(nulout,'(/,a)') myname//': Configuring ground-based radar VarBC'

! default settings:
! ----------------
DO is = 1, SIZE(yconfig,1)
  yconfig(is)%name       = ' '  
  yconfig(is)%nbufrid    = -1
  yconfig(is)%compoid    = ' '
  yconfig(is)%nparam     = 0  
  yconfig(is)%npredcs(:) = 0
  yconfig(is)%zparams(:) = RMDI
  yconfig(is)%llconst(:) = .false.
  yconfig(is)%dfgdep     = 5.0_JPRB
  yconfig(is)%qcparms    = (/999.0_JPRB,30.0_JPRB/)  ! quality control parameters
  yconfig(is)%nbgstdv    = 0
  yconfig(is)%llmode     = .false. 
ENDDO

! Default resolution used in 4D-Var trajectories (to be overwritten from namelist)
nhresol=1279
 
ic = 0
ic = ic + 1
yconfig(ic)%name = 'NCEP Stage IV'
yconfig(ic)%compoid = 'STAGE IV'
yconfig(ic)%nbufrid = 125
yconfig(ic)%nparam = 6
yconfig(ic)%npredcs(1:6) = (/19,20,21,22,23,24/)
! A-priori values of VarBC coefficients
!yconfig(ic)%zparams(1:6) = (/-0.01,0.0,0.0,0.02,0.025,0.03/)

ic = ic + 1
yconfig(ic)%name = 'OPERA/Odyssey'
yconfig(ic)%compoid = 'OPERA'
yconfig(ic)%nbufrid = 125
yconfig(ic)%nparam = 6
yconfig(ic)%npredcs(1:6) = (/19,20,21,22,23,24/)

! Switches by radar type:
! -----------------------
lbc_NEXRAD = .true.
lbc_OPERA = .true.

! Panic button:
! ------------
lbc_gbrad = .true. ! If this is false then no bias correction

! Background error parameters by radar type.
! Reference value for T1279 resolution:
! -----------------------------------------
nbg_NEXRAD=20000
nbg_OPERA=20000

! Minimum eq #obs
! ---------------
nbg_NEXRAD_min=100
nbg_OPERA_min=100

! Force coldstart: (should only be activated occasionally, via namelist)
!----------------
lcoldstart_gbrad = .false. ! If this is true, then force cold-start

! All parameters constant:
! -----------------------
lconst = .false.

! Correct mode rather than mean:
! -----------------------------
lmode = .false.

! Cold start option:
! ------------------
ncstart_gbrad = CSTART_ZERO

WRITE(nulout,'(a)') myname//': Reading namelist NAMVARBC_GBRAD, first iteration'
CALL posnam(nulnam,'NAMVARBC_GBRAD')
READ(nulnam,NAMVARBC_GBRAD)

ic = 0
ic = ic + 1
IF (.NOT. (lbc_gbrad .AND. lbc_NEXRAD)) yconfig(ic)%nparam = 0       
ic = ic + 1
IF (.NOT. (lbc_gbrad .AND. lbc_OPERA)) yconfig(ic)%nparam = 0       

! Background error parameters by radar type.
! Dependent on 4D-Var trajectory resolution
! with minimum value set to nbg_XXX_min.
! ------------------------------------------
ic = 0
ic = ic + 1
yconfig(ic)%nbgstdv = MAX(NINT(REAL(nbg_NEXRAD,JPRB)*(REAL(nhresol,JPRB)/REAL(1279,JPRB))**2), &
                   &      nbg_NEXRAD_min)
ic = ic + 1
yconfig(ic)%nbgstdv = MAX(NINT(REAL(nbg_OPERA,JPRB)*(REAL(nhresol,JPRB)/REAL(1279,JPRB))**2), &
                   &      nbg_OPERA_min)

DO is = 1, SIZE(yconfig,1)
  yconfig(is)%llconst(:) = lconst  
  yconfig(is)%llmode     = lmode  
  yconfig(is)%ncstart    = ncstart_gbrad 
ENDDO

! Override settings for individual radar types/predictors:
! --------------------------------------------------------
WRITE(nulout,'(a)') myname//': Reading namelist NAMVARBC_GBRAD, second iteration'
CALL posnam(nulnam,'NAMVARBC_GBRAD')
READ(nulnam,NAMVARBC_GBRAD)

ic = 0
ic = ic + 1
IF (lbc_gbrad .AND. lbc_NEXRAD) THEN
  WRITE(nulout,'(a,1x,i8)') myname//': nbgstdv for NEXRAD data :',yconfig(ic)%nbgstdv 
ENDIF
ic = ic + 1
IF (lbc_gbrad .AND. lbc_OPERA) THEN
  WRITE(nulout,'(a,1x,i8)') myname//': nbgstdv for OPERA data :',yconfig(ic)%nbgstdv 
ENDIF
   
IF (lhook) CALL dr_hook('VarBC_gbrad:config',1,zhook_handle)

END SUBROUTINE config
!-----------------------------------------------------------------------

SUBROUTINE encode_groupkey (cdkey, kbufrid, cdcompoid)

!-----------------------------------------------------------------------
! Encodes group description

! cdkey:  encoded string defining a group of radar composite data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(OUT) :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: kbufrid
CHARACTER(LEN=8)  , INTENT(IN)  :: cdcompoid

REAL(KIND=JPRB) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (encode_groupkey)'

IF (LHOOK) CALL dr_hook('VARBC_GBRAD:ENCODE_GROUPKEY',0,zhook_handle)

WRITE(cdkey,'(i10,1x,a8)') kbufrid, cdcompoid

IF (LHOOK) CALL dr_hook('VARBC_GBRAD:ENCODE_GROUPKEY',1,zhook_handle)

END SUBROUTINE encode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE decode_groupkey (cdkey, kbufrid, cdcompoid)

!-----------------------------------------------------------------------
! Decodes group description

! cdkey:  encoded string defining a group of radar composite data
!-----------------------------------------------------------------------
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: kbufrid
CHARACTER(LEN=8)  , INTENT(OUT) :: cdcompoid

REAL(KIND=JPRB) :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (decode_groupkey)'

IF (LHOOK) CALL dr_hook('VARBC_GBRAD:DECODE_GROUPKEY',0,zhook_handle)

READ(cdkey,'(i10,1x,a8)') kbufrid, cdcompoid

IF (LHOOK) CALL dr_hook('VARBC_GBRAD:DECODE_GROUPKEY',1,zhook_handle)

END SUBROUTINE decode_groupkey
!-----------------------------------------------------------------------

SUBROUTINE groupdescr (cdkey, cdescr)

!-----------------------------------------------------------------------
! Returns group description

! cdkey:      encoded string defining a group of radiance data
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(IN)  :: cdkey
CHARACTER(LEN=*), INTENT(OUT) :: cdescr

CHARACTER(LEN=80)  :: cldesc
CHARACTER(LEN=8)   :: clcompoid
INTEGER(KIND=JPIM) :: ibufrid, j, ilen
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (groupdescr)'

IF (lhook) CALL dr_hook('VarBC_gbrad:groupdescr',0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, clcompoid)

! Fallback string

WRITE(cldesc,'(a,4x,a,i0,a,1x,a8)') 'ground-based radar composites', &
          & ' bufrid=', ibufrid,' compoid=', clcompoid

ilen = LEN(cldesc)
IF (LEN(cdescr)<ilen) CALL ABOR1(myname//': Increase string length')

cdescr(1:ilen) = cldesc

IF (lhook) CALL dr_hook('VarBC_gbrad:groupdescr',1,zhook_handle)

END SUBROUTINE groupdescr
!-----------------------------------------------------------------------

SUBROUTINE find_groups (cdkeys, kng)

!-----------------------------------------------------------------------
!   find_groups - Find data groups present in ODB requiring VarBC

!   Interface.
!   ----------
!   CALL find_groups (cdkeys, kng)

!       cdkeys(1:kng)    group descriptions

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(OUT) :: cdkeys(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: kng

INTEGER(KIND=JPIM) :: iret, info(1), ic, is, js, j
INTEGER(KIND=JPIM) :: ibufrid
INTEGER(KIND=JPIM) :: i_ybufrid(size(yconfig))
CHARACTER(LEN=1)   :: cout(8) 
CHARACTER(LEN=8)   :: clcompoid, clcompoid_odb
CHARACTER(LEN=8)   :: cl_ycompoid(size(yconfig))
REAL(KIND=JPRB)    :: zinfo(0)
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (find_groups)'

#include "openmp_obs.h"

IF (lhook) CALL dr_hook('VarBC_gbrad:find_groups',0,zhook_handle)

WRITE(nulout,'(a)') myname//': Looking for ground-based radar data groups (composites)..'

! Find all radar composites in the present data 
! ---------------------------------------------

CALL getdb('GETGBRADID', 0, iret, info, 0, zinfo, 0, &
          & -1, -1, -1, -1, -1, -1)  

! ROBSU(:,MDB_SUBTYPE_AT_HDR) contains bufrid
! ROBSU(:,MDB_SOURCE_AT_HDR) contains radar composite name

ic = 0
DO is = 1, size(yconfig)  ! For each type of radar composite, ..
  ibufrid = yconfig(is)%nbufrid
  clcompoid = yconfig(is)%compoid
  DO j = 1, NROWS_ROBSU ! .. find all distinct bufrid's
!   ODB source info needs to be converted from type real to character string.
    cout = transfer(ROBSU(j,MDB_SOURCE_AT_HDR),cout)
    write(clcompoid_odb,'(8a1)') cout
    IF (ROBSU(j,MDB_SUBTYPE_AT_HDR) /= ibufrid .OR. clcompoid_odb /= clcompoid) CYCLE 
    ic = ic + 1
    WRITE(nulout,'(a,i4,a,a8)') myname//': bufrid=', ibufrid,' radar composite=', clcompoid
    i_ybufrid(ic)=ibufrid
    cl_ycompoid(ic)=clcompoid
    EXIT
  ENDDO
ENDDO

CALL putdb('GETGBRADID', 0, iret, info, 0, zinfo, 0)

! Return group descriptions for VarBC
! -----------------------------------
kng=0
IF (lbc_gbrad .and. ic > 0) THEN
  DO is = 1, ic  ! Look at each radar composite
    ibufrid = i_ybufrid(is)
    clcompoid = cl_ycompoid(is)
    DO js = 1, size(yconfig)     
      IF (yconfig(js)%nbufrid == ibufrid .AND. yconfig(js)%compoid == clcompoid .AND. &
        & yconfig(js)%nparam > 0) THEN
!       This group requires bias correction; add it to the list of keys
        kng = kng + 1
        IF (kng > size(cdkeys)) CALL ABOR1(myname//': Insufficient allocation.')
        CALL encode_groupkey (cdkeys(kng), ibufrid, clcompoid)
      ENDIF
    ENDDO
  ENDDO
  WRITE(nulout,'(a,i3,a)') myname//': ', kng, ' radar composite(s) for VarBC'
ENDIF

IF (lhook) CALL dr_hook('VarBC_gbrad:find_groups',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE find_groups
!-----------------------------------------------------------------------------

SUBROUTINE get_min ( cdkey, knparam, &
                   & ldconst, kbgstdv, ldmode, pdfgdep )

!-----------------------------------------------------------------------
!   get_min - Return parameters used in the minimisation for a particular 
!             group of radar data

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/10/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!-----------------------------------------------------------------------

CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(IN)  :: knparam
INTEGER(KIND=JPIM), INTENT(OUT) :: kbgstdv
LOGICAL           , INTENT(OUT) :: ldconst(knparam), ldmode
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep

INTEGER(KIND=JPIM) :: js, ibufrid
LOGICAL            :: llmatch
REAL(KIND=JPRB)    :: zhook_handle
CHARACTER(LEN=8)   :: clcompoid

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_min)'

IF (lhook) CALL dr_hook('VarBC_gbrad:get_min',0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, clcompoid)

DO js = 1, size(yconfig)
  IF (yconfig(js)%nbufrid == ibufrid .AND. yconfig(js)%compoid == clcompoid) THEN
    IF (knparam /= yconfig(js)%nparam) THEN
      WRITE(nulout,'(a)'   ) myname//': Parameter mismatch!'
      WRITE(nulout,'(2a)'  ) ' groupkey=', cdkey
      WRITE(nulout,'(a,i0)') ' nparam=', knparam
      WRITE(nulout,'(a,i0)') ' yconfig(js)%nparam=', yconfig(js)%nparam  
      CALL ABOR1(myname//': Number of parameters does not match.')
    ENDIF
  ENDIF
ENDDO

llmatch = .false.    
DO js = 1, size(yconfig)
  IF (yconfig(js)%nbufrid == ibufrid .AND. yconfig(js)%compoid == clcompoid) THEN
    ldconst(:) = yconfig(js)%llconst(1:knparam)
    kbgstdv    = yconfig(js)%nbgstdv
    ldmode     = yconfig(js)%llmode
    pdfgdep    = yconfig(js)%dfgdep
    llmatch = .true.
    EXIT
  ENDIF
ENDDO

IF (.NOT. llmatch) CALL ABOR1(myname//': No match.')

IF (lhook) CALL dr_hook('VarBC_gbrad:get_min',1,zhook_handle)

END SUBROUTINE get_min
!-----------------------------------------------------------------------------

SUBROUTINE get_predictors ( cdkey, knparam, &
                          & kpredcs, pparams, ldreset, kcstart, pdfgdep, pqcparms)

! Return list of predictors, a-priori parameter values, ..
 
CHARACTER(LEN=*)  , INTENT(IN)  :: cdkey
INTEGER(KIND=JPIM), INTENT(OUT) :: knparam, kcstart
LOGICAL           , INTENT(OUT) :: ldreset
INTEGER(KIND=JPIM), INTENT(OUT) :: kpredcs(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pparams(jpmxnp)
REAL(KIND=JPRB)   , INTENT(OUT) :: pdfgdep
REAL(KIND=JPRB)   , INTENT(OUT) :: pqcparms(jpmxnqc)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (get_predictors)'

INTEGER(KIND=JPIM) :: ibufrid, js
CHARACTER(LEN=8)   :: clcompoid
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL dr_hook('VarBC_gbrad:get_predictors',0,zhook_handle)

CALL decode_groupkey (cdkey, ibufrid, clcompoid)

knparam=0

DO js = 1, size(yconfig)
  IF (yconfig(js)%nbufrid == ibufrid .AND. yconfig(js)%compoid == clcompoid) THEN
    knparam = yconfig(js)%nparam
    IF (knparam > 0) THEN
      kpredcs(1:knparam) = yconfig(js)%npredcs(1:knparam)
      pparams(1:knparam) = yconfig(js)%zparams(1:knparam)
    ENDIF 
    kcstart = yconfig(js)%ncstart
    ldreset = yconfig(js)%lreset
    pdfgdep = yconfig(js)%dfgdep
    pqcparms(1:jpmxnqc)= yconfig(js)%qcparms(1:jpmxnqc)
  ENDIF
ENDDO

IF (lhook) CALL dr_hook('VarBC_gbrad:get_predictors',1,zhook_handle)

END SUBROUTINE get_predictors
!-----------------------------------------------------------------------------

SUBROUTINE set_varbcix (cdkeys, kix, kng)

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!   2010/09/17  Philippe Lopez, ECMWF : ground-based radar rain composites.
!   2013/08/13  Philippe Lopez, ECMWF : added OPERA rain composites.
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN) :: kix(kng), kng
CHARACTER(LEN=*)  , INTENT(IN) :: cdkeys(kng)

INTEGER(KIND=JPIM) :: iret, ilen, jg, info(1), jobs
INTEGER(KIND=JPIM) :: ibufrid, ibody
REAL(KIND=JPRB)    :: zinfo(0), zhook_handle
CHARACTER(LEN=1)   :: cout(8)
CHARACTER(LEN=8)   :: clcompoid, clcompoid_odb

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (set_varbcix)'


#include "openmp_obs.h"

IF (lhook) CALL dr_hook('VarBC_gbrad:set_varbcix',0,zhook_handle)

WRITE (nulout,'(/,a)') myname//': Setting VarBC group indices (varbc_ix@body) in ODB'

CALL GETDB('VARBC_GBRAD',0,iret,info,0,zinfo,0, -1, -1, -1, -1, -1, -1)  

ilen = iret
DO jg = 1, kng

  CALL decode_groupkey (cdkeys(jg), ibufrid, clcompoid)

  DO jobs = 1, ilen

!   ODB source info needs to be converted from type real to character string.
    cout = transfer(ROBHDR(jobs,MDB_SOURCE_AT_HDR),cout)
    write(clcompoid_odb,'(8a1)') cout

    IF (ROBHDR(jobs,MDB_SUBTYPE_AT_HDR) == ibufrid .AND. clcompoid_odb == clcompoid) THEN  

      DO ibody = MLNKH2B(jobs), MLNKH2B(jobs+1)-1
        ROBODY(ibody,MDB_VARBC_IX_AT_BODY) = kix(jg)
      ENDDO

    ENDIF

  ENDDO
  
ENDDO

CALL PUTDB('VARBC_GBRAD',0,iret,info,0,zinfo,0)

IF (lhook) CALL dr_hook('VarBC_gbrad:set_varbcix',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE set_varbcix
!-----------------------------------------------------------------------------

END MODULE VARBC_GBRAD
