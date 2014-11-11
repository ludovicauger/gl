subroutine inibufr

!  Read the BUFR configuration file to set up utility arrays

use globvar
use bufrcodes

implicit none

character (len=160) :: cline         ! buffer string for reading file
integer, parameter  :: ibuflen=1000  ! max items allowed in a config block
character (len=20)  :: ctag(ibuflen) ! short strings from block
character (len=50)  :: cstr(ibuflen) ! long strings from block
character (len=50)  :: cfmt          ! format string for parsing config data
character (len= 1)  :: ccolumns      ! to determine layout of config file
integer icolumnss,icolumnsp
integer nbitem,jj

integer, allocatable :: idummycode(:)
character (len=160), allocatable  :: cdummyname(:)

! ndatabase determine if BUFR or ODB variables are going to be used

if (cobsformat=='BUFR') then
  ndatabase=1
else
  ndatabase=2
endif

print*,'inibufr: opening bufr/odb config file, name=',trim(ccodecfgFname)
open(iunit,file=ccodecfgFname)

loopblocks : do
  read(iunit,fmt='(a160)',end=991,err=999) cline

  if (iverb>2) print*,'inibufr: read line=',cline(1:30)
  if ((cline=='').or.(cline(1:1)=='#')) cycle     ! skip blank comment lines

  if (cline(1:6)=='BEGIN ') then                  ! start of a block
    cline=cline(7:)
    if (iverb>0) print*,'inibufr: parsing config block named ',trim(cline)
    read(iunit,fmt='(a50)',end=992,err=999) cfmt
    select case (cline)

      ! For comments on below, look into the config file.
      ! Sorry I do not know how to make this code more compact (f90 won't 
      !  allocate arrays in a subroutine and I am too lazy to use pointers.
      !  Also, array syntax doesn't seem to work for internal I/O. )

      case ('TYPES')
        call loadcfg(nbitem)
        if (iverb>1) print*,'inibufr:block TYPES obsolete, no longer initialized.'

      case ('SUBTYPES')
        ccolumns=cfmt(2:2)
        if (lge(ccolumns,'1') .and. lle(ccolumns,'9')) then
          read(ccolumns,'(I1)') icolumnss
        else
          icolumnss=1
        endif
        ndatabase=min(ndatabase,icolumnss)
        call loadcfg(nbitem)
        allocate(isubtypcode(nbitem,icolumnss), &
         & csubtyptyp(nbitem),csubtypname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) isubtypcode(jj,:),&
           & csubtyptyp(jj),csubtypname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',isubtypcode(jj,:), &
           & '#',csubtyptyp(jj),'#',trim(csubtypname(jj))
        enddo

      case ('REPORTEVENTS')
        call loadcfg(nbitem)
        allocate(irepevbit(nbitem),crepevname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) irepevbit(jj),crepevname(jj)
          if(iverb>1) print*,'inibufr:',jj,'#',irepevbit(jj),'#', &
                trim(crepevname(jj))
        enddo

      case ('STATUS')
        call loadcfg(nbitem)
        allocate(istabit(nbitem),cstaname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) istabit(jj),cstaname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',istabit(jj),'#', &
                trim(cstaname(jj))
        enddo

      case ('PARAMS')
        ccolumns=cfmt(2:2)
        if (lge(ccolumns,'1') .and. lle(ccolumns,'9')) then
          read(ccolumns,'(I1)') icolumnsp
        else
          icolumnsp=1
        endif

        call loadcfg(nbitem)
        allocate(iparcode(nbitem,icolumnsp),cpartag(nbitem),cparname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) iparcode(jj,:),cpartag(jj),cparname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',iparcode(jj,:),'#', &
                cpartag(jj),'#',trim(cparname(jj))
        enddo

      case ('DATUMFLAGS')
        call loadcfg(nbitem)
        allocate(idatflval(nbitem),cdatflname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) idatflval(jj),cdatflname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',idatflval(jj),'#', &
                trim(cdatflname(jj))
        enddo

      case ('DATUMEVENTS')
        call loadcfg(nbitem)
        allocate(idatevbit(nbitem),cdatevname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) idatevbit(jj),cdatevname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',idatevbit(jj),'#', &
                trim(cdatevname(jj))
        enddo

      case ('INSTRUMENTS')
        call loadcfg(nbitem)
        allocate(iinstcode(nbitem),cinstname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) iinstcode(jj),cinstname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',iinstcode(jj),'#', &
                trim(cinstname(jj))
        enddo

      case ('DATASTREAMS')
        call loadcfg(nbitem)
        allocate(idatastreamcode(nbitem),cdatastreamname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) idatastreamcode(jj),cdatastreamname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',idatastreamcode(jj),'#', &
                trim(cdatastreamname(jj))
        enddo
      case ('REPORTTYPE')
        if (trim(cfmt)/="(i3,1x,i8,1x,i3,1x,i3,1x,i5,1x,i4,1x,a7,1x,a40)") then
          print *, "Obsolete formatting. Ignore REPORTTYPE reading from bufrodbcodes.cfg!"
        else
         call loadcfg(nbitem)
         allocate(iireporttype(nbitem),reporttype_satid(nbitem))
         allocate(reporttype_sensor(nbitem),reporttype_desc(nbitem))
         allocate(reporttype_codetype(nbitem),reporttype_codename(nbitem))
         allocate(reporttype_group(nbitem),reporttype_bufrtyp(nbitem))
         do jj=1,nbitem
           read(cval(jj),cfmt,err=993) reporttype_group(jj),iireporttype(jj)   ,&
            reporttype_codetype(jj),reporttype_bufrtyp(jj),reporttype_satid(jj),&
             reporttype_sensor(jj),reporttype_codename(jj),reporttype_desc(jj)
           if (iverb>1) print*,'inibufr: reportype',jj,'#',iireporttype(jj),'#', &
              reporttype_satid(jj),reporttype_sensor(jj), reporttype_desc(jj)
         enddo
        endif
      case default
        print*,'inibufr:  Ignore unknown block name '//cline
        call loadcfg(nbitem)
        if (allocated(idummycode)) deallocate(idummycode)
        if (allocated(cdummyname)) deallocate(cdummyname)
        allocate(idummycode(nbitem),cdummyname(nbitem))
        do jj=1,nbitem
          read(cval(jj),cfmt,err=993) idummycode(jj),cdummyname(jj)
          if (iverb>1) print*,'inibufr:',jj,'#',idummycode(jj),'#', &
                trim(cdummyname(jj))
        enddo
    end select
  endif
enddo loopblocks

991 continue
if (iverb>2) print*,'inibufr: ndatabase=',ndatabase
if (icolumnss .ne. icolumnsp)  &
   & call abor1('inibufr: error in configuration file')
print*,'inibufr: bufr/odb codes set up ok from config file'
print*,' '
return

992 call abor1('inibufr:block not closed in config file')
993 call abor1('inibufr:problem on formatted internal string read')
999 call abor1('inibufr:abnormal i/o event when reading config file')

end
