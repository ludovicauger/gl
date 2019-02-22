subroutine hop_decide_required_sqls(iobstype, icodetype, isensor, cl_dbname, &
                                  & ll_robhdr, ll_robody, ll_sathdr, ll_satbody, ll_robsu, & 
                                  & cl_robhdr_sql, cl_robody_sql, cl_sathdr_sql, cl_satbody_sql, cl_robsu_sql)

!**** Decide which SQLs need to be run in ODB for this obstype and codetype in hop, hoptl and hopad.
!     This routine avoids repeated code and copies functionality originally found in ctxinitdb.F90 and getdb.F90
! 
!     Peter Lean        August 24th, 2015
!****

use parkind1, only                 : jpim, jprb
use yomct0,   only                 : nconf, LCANARI
use yomcoctp, only                 : nsatob, nsatem, nallsky, nscatt, ngthrb, nstresat, nssmi, &
                                   & nsmos, ntcwc, nlimb, nlrad, ngpsro, nradar, &
                                   & ngbrad, nsynop, ndribu, ntemp, npilot, nairep, nraingg, &
                                   & ndwlpcd, nlidar
use yomhook,  only                 : lhook, dr_hook
use yomvar,   only                 : lcldsink

implicit none

integer(kind=jpim), intent(in)    :: iobstype,icodetype,isensor
character(len=20),  intent(in)    :: cl_dbname
logical, intent(inout)            :: ll_robhdr,ll_robody,ll_sathdr,ll_satbody,ll_robsu
character(len=128), intent(out)   :: cl_robhdr_sql,cl_robody_sql,cl_sathdr_sql,cl_satbody_sql,cl_robsu_sql

logical                           :: llsatem,llsatob,lllrad,llradar,llresat,llgbrad,    & 
                                   & llgpsro,llecma,llconv,llraingg,llsmos,llaeolusl2bp,lltemp, &
                                   & llallsky,llscatt,llrad1c,llssmi,lltcwv,llmin
                                   
logical                           :: llminim,lltraj

real(kind=jprb)                   :: zhook_handle

if (lhook) call dr_hook('hop_decide_required_sqls',0,zhook_handle)

llmin=nconf==131

llrad1c     = .false.
llsatem     = .false.
llscatt     = .false.
llsatob     = .false.
lllrad      = .false.
llssmi      = .false.
llradar     = .false.
llresat     = .false.
llgbrad     = .false.
llgpsro     = .false.
llecma      = .false.
llconv      = .false.
llraingg    = .false.
llsmos      = .false.
llaeolusl2bp= .false.
llallsky    = .false.
lltcwv      = .false.
lltemp      = .false.
llallsky    = .false.
llscatt     = .false.
llrad1c     = .false.
llssmi      = .false.
lltcwv      = .false.

llecma       = (trim(cl_dbname) == "ECMA")

! Obstype
llsatob      = (iobstype == nsatob)
llsatem      = (iobstype == nsatem)
llallsky     = (iobstype == nallsky)
llscatt      = (iobstype == nscatt)

! Codetype
if (llsatem) then
  llrad1c    = (icodetype == ngthrb)
  llresat    = (icodetype == nstresat)
  llssmi     = (icodetype == nssmi)
  llsmos     = (icodetype == nsmos)
  lltcwv     = (icodetype == ntcwc)
else if (llallsky) then
  llrad1c    = .false.
  llresat    = .false.
  llssmi     = (icodetype == nssmi)
  llsmos     = .false.
  lltcwv     = .false.
else
  llrad1c    = .false.
  llresat    = .false.
  llssmi     = .false.
  llsmos     = .false.
  lltcwv     = .false.
endif

llaeolusl2bp = (iobstype == nlidar .and. icodetype == ndwlpcd )
lltemp       = (iobstype == ntemp )
lllrad       = (iobstype == nlimb .and. icodetype == nlrad)
llgpsro      = (iobstype == nlimb .and. icodetype == ngpsro)
llradar      = (iobstype == nradar)
llgbrad      = (iobstype == ngbrad)
llconv       = (iobstype == nsynop .or. iobstype == ndribu .or. iobstype == ntemp .or.  &
                &   iobstype == npilot .or. iobstype == nairep )
llraingg     = (iobstype == nraingg)

ll_robody  = .false.
ll_sathdr  = .false.
ll_satbody = .false.
ll_robsu   = .false.

ll_robhdr  = .true.
ll_robody  = .true.
cl_robhdr_sql = 'robhdr'
cl_robsu_sql   = ''
if (llmin) then
    ! Minimisation
    cl_robody_sql = 'robody_min'
else
    ! traj
    cl_robody_sql = 'robody'
endif

if (llrad1c) then
    if(.not.llecma) then
        cl_sathdr_sql  = 'sat_atovs_min'
        cl_satbody_sql = 'satbody_atovs_min'
    else
       !Thib: to switch on in order to use AVHRR collocated pixels
       !if (isensor==16 .or. isensor==27) then
       !   cl_sathdr_sql  = 'sat_atovs_hyper'
       !else
          cl_sathdr_sql  = 'sat_atovs'
       !end if
        cl_satbody_sql = 'satbody_atovs'
    endif
    if (lcldsink) then
      cl_robsu_sql   = 'sathdr_cloud_sink'
      ll_robsu       = .true.
    endif
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llsatob) then
    cl_sathdr_sql  = 'sat_satob'
    ll_sathdr      = .true.
else if (lllrad) then
    cl_sathdr_sql  = 'sat_lrad'
    ll_sathdr      = .true.
else if (llssmi) then
    cl_sathdr_sql  = 'sat_ssmi'
    cl_satbody_sql = 'satbody_allsky'
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llradar) then
    cl_sathdr_sql  = 'sathdr_radar'
    cl_satbody_sql = 'satbody_radar'
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llresat) then
    cl_sathdr_sql  = 'get_soe_resat'
    cl_satbody_sql = 'ak_resat_averaging_kernel'
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llgbrad) then
    cl_sathdr_sql  = 'gbrad_rr'
    cl_satbody_sql = 'gbrad_body_rr'
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llgpsro) then
    cl_sathdr_sql  = 'sat_gpsro'
    cl_satbody_sql = 'satbody_gpsro'
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llaeolusl2bp) then
    if (llecma) then
        cl_sathdr_sql = 'sat_aeolusl2c'
        ll_sathdr     = .true.
    else
        cl_sathdr_sql = 'sat_aeolusl2c'
        ll_sathdr     = .true.
    end if
else if (llconv) then
    cl_robsu_sql   = 'conv_hdr'
    ll_robsu       = .true.
else if (llraingg) then
    cl_sathdr_sql  = 'raingg_rr'
    cl_satbody_sql = 'raingg_body_rr'
    ll_sathdr      = .true.
    ll_satbody     = .true.
else if (llsmos) then
    cl_sathdr_sql  = 'sat_smos'
    ll_sathdr      = .true.
end if

if (LCANARI) then
    cl_robhdr_sql='canari_'//trim(cl_robhdr_sql)
    cl_robody_sql='canari_'//trim(cl_robody_sql)
    cl_robsu_sql='canari_'//trim(cl_robsu_sql)
endif

if (lhook) call dr_hook('hop_decide_required_sqls',1,zhook_handle)

end subroutine hop_decide_required_sqls
