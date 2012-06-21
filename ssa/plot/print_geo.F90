SUBROUTINE print_geo(KOUT,&
     &cd_geofile, cd_header, cd_target,&
     &praw_table, knominal,&
     &kvarno, kobstype, kcodetype,&
     &pa, pb)
#include "tsmbkind.h"

USE PAROBS
USE YOMIODSSA
USE YOMNUMC

IMPLICIT NONE

INTEGER_M,          intent(in) :: KOUT, knominal
character(len=*), intent(in) :: cd_geofile, cd_header, cd_target
REAL_B,             intent(in) :: praw_table(:,:)
INTEGER_M,          intent(in) :: kvarno, kobstype, kcodetype
REAL_B, intent(in), optional   :: pa, pb

! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, n
INTEGER_M :: ivarno, i_obstype, i_codetype
INTEGER_M :: idx, itime, idate, ilevel
INTEGER_M :: icount
REAL_B :: zvar, zlat, zlon
REAL_B :: zmin, zmax, zdummy
REAL_B :: zoutflags, zstatid
logical LL_scaling
character(len=8) cl_statid

#include "stmfunc.h"

write(KOUT,'(1x,a)')&
     &'PRINT_GEO: Writing Metview/GEOSTAT-file="'//&
     &trim(adjustl(cd_geofile))//'" on '//&
     &trim(adjustl(cd_target))//' for '//&
     &trim(adjustl(cd_header))

LL_scaling = present(pa) .and. present(pb)
if (LL_scaling) then
  write(KOUT,'(1x,2(a,f10.3))')&
   &'           Scaling factors: A=',pa,', B=',pb   
endif

open(NIOGEO, file=cd_geofile, status='unknown', position='rewind')

1000 format((a))
1100 format(f7.2,1x,f7.2,1x,i5,1x,i8,1x,i4,1x,f9.3,1x,'# ',a8)
1200 format(a1,a6,1x,a7,1x,a2,1x,a8,1x,a4,1x,a9)
1300 format(1x,a,f9.3)

write(NIOGEO,1000) '#GEO','#----  '//cd_header, '#DATA'
write(NIOGEO,1200) '#','Lat','Lon','Lv','Date','Time','Value'

zdummy = 0
zmin = +huge(zdummy)
zmax = -huge(zdummy)
icount = 0

idx = 0
if      (cd_target == 'VAR1')  then
  idx = jpraw_var1
else if (cd_target == 'VAR2')  then
  idx = jpraw_var2
else if (cd_target == 'DEPAR' .or. cd_target == 'VAR3') then
  idx = jpraw_departure
else if (cd_target == 'MODOR' .or. cd_target == 'VAR4') then
  idx = jpraw_modor
else if (cd_target == 'AN_DEPAR' .or. cd_target == 'VAR5') then
  idx = jpraw_an_depar
else if (cd_target == 'FGUESS' .or. cd_target == 'VAR6') then
  idx = jpraw_fguess
else if (cd_target == 'ALT') then
  idx = jpraw_alt
endif

if (idx <= 0.or. idx > JPRAW_MAXSIZE) goto 9999

n = size(praw_table, dim=2)

do j=1,n
  ivarno = IGET_VARNO(praw_table(jpraw_var_no, j))
  zoutflags = praw_table(jpraw_output_flags,j)

  if (  zoutflags == 0.and.(ivarno == kvarno .or. kvarno == -1)) then

    i_obstype  = IGET_OBSTYPE(praw_table(jpraw_var_no, j))
    i_codetype = IGET_CODETYPE(praw_table(jpraw_var_no, j))
    ilevel     = IFORM_VOC(0, i_obstype, i_codetype)

    if ( (kobstype  == -1.or. i_obstype  == kobstype) .and.&
     &(kcodetype == -1.or. i_codetype == kcodetype) ) then

      zvar = praw_table(idx, j)

      if (zvar /= RMDI) then
        idate = int(praw_table(jpraw_obstime, j))
        itime = nint(1.0D6 * (praw_table(jpraw_obstime, j) - idate))
        itime = itime/100

        zlat = praw_table(jpraw_lat, j)
        zlon = praw_table(jpraw_lon, j)

        cl_statid = 'NeverUsd'
        zstatid = praw_table(jpraw_statid,j)
        if (zstatid /= RMDI) cl_statid = transfer(zstatid, cl_statid)

        if (zlat /= RMDI .and. zlon /= RMDI) then
          if (LL_scaling) zvar = pa*zvar + pb
          write(NIOGEO, 1100)&
           &zlat, zlon, ilevel, idate, itime, zvar,&
           &cl_statid
          zmin = min(zmin, zvar)
          zmax = max(zmax, zvar)
          icount = icount + 1
        endif
      endif

    endif

  endif
enddo

9999 continue
close(NIOGEO)

write(KOUT,*) '  No. of values written: ',icount,&
     &' out of ',knominal,' possible'
if (icount > 0) then
  write(KOUT,1300) '  Minimum value : ',zmin
  write(KOUT,1300) '  Maximum value : ',zmax
endif

END SUBROUTINE print_geo
