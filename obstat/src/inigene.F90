subroutine inigene

!  Read the General configuration file to set up utility arrays

use globvar
use general

implicit none

character (len=160) :: cline        ! buffer string for reading file
integer, parameter  :: ibuflen=1000 ! max items allowed in a config block
character (len=20)  :: ctag(ibuflen) ! short strings from block
character (len=50)  :: cstr(ibuflen) ! long strings from block
character (len=20)  :: cfmt      ! format string for parsing config data
integer jj,nbitem

print*,'inigene: opening general config file, name=',trim(cgenecfgFname)
open(iunit,file=cgenecfgFname)

loopblocks : do
  read(iunit,fmt='(a160)',end=991,err=999) cline

  if (iverb>2) print*,'inigene: read line=',cline(1:30)
  if ((cline=='').or.(cline(1:1)=='#')) cycle     ! skip blank&comment lines

  if (cline(1:6)=='BEGIN ') then                  ! start of a block
    cline=cline(7:)
    print*,'inigene: parsing config block named ',trim(cline)
    read(iunit,fmt='(a20)',end=992,err=999) cfmt
    if (iverb>2) print*,'inigene: read format=',cfmt
    select case (cline)

      ! For comments on below, look into the config file.

      case ('RMSPRESSURES')
        call loadcfg(nbitem)
        allocate(rmsp(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) rmsp(jj)
          if (iverb>1) print*,'inigene:',jj,'#',rmsp(jj)
        enddo

      case ('AREANAMES')
        call loadcfg(nbitem)
        allocate(careaname(nbitem),zlimareaN(nbitem),zlimareaS(nbitem), &
                                   zlimareaE(nbitem),zlimareaW(nbitem)    )
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) careaname(jj), &
             zlimareaN(jj),zlimareaS(jj),zlimareaE(jj),zlimareaW(jj)
          if (iverb>1) print*,'inigene:',jj,'#',careaname(jj),'#', &
             zlimareaN(jj),zlimareaS(jj),zlimareaE(jj),zlimareaW(jj)
        enddo

      case ('PLOTATTRIBUTES')
        call loadcfg(nbitem)
        allocate(cplstyle(nbitem),cplcolour(nbitem),iplthick(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) cplstyle(jj),cplcolour(jj),iplthick(jj)
          if(iverb>1) print*,'inigene:',jj,'#', &
                cplstyle(jj),cplcolour(jj),iplthick(jj)
        enddo

      case ('PLOTAIRS')
        call loadcfg(nbitem)
        allocate(cplstyle_airs(nbitem),cplcolour_airs(nbitem),iplthick_airs(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) cplstyle_airs(jj),cplcolour_airs(jj), &
                                      iplthick_airs(jj)
          if(iverb>1) print*,'inigene:',jj,'#', &
                cplstyle_airs(jj),cplcolour_airs(jj),iplthick_airs(jj)
        enddo

      case ('PLOTGPS')
        call loadcfg(nbitem)
        allocate(cplstyle_gps(nbitem),cplcolour_gps(nbitem),iplthick_gps(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) cplstyle_gps(jj),cplcolour_gps(jj), &
                                      iplthick_gps(jj)
          if(iverb>1) print*,'inigene:',jj,'#', &
                cplstyle_gps(jj),cplcolour_gps(jj),iplthick_gps(jj)
        enddo

      case default
        call abor1('inigene:  unknown block name '//cline)
    end select
  endif
enddo loopblocks

991 continue
print*,'inigene: bufr codes set up ok from config file'
print*,' '
return
992 call abor1('inigene:block not closed in config file')
993 call abor1('inigene:problem on formatted internal string read')
999 call abor1('inigene:abnormal i/o event when reading config file')

end
 
