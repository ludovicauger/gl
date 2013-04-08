program odb2ifsreports
! Convert odb2 schema to a prescribed one, and use reportype-dependent IFS template
! Replace missing values in some prescribed columns by external (high-res) model info
! Hans Hersbach, ECMWF  August 2012
# ifdef ODB_API_SUPPORT

  use odb2
  use merge_model_info
  use mpl_module, only : mpl_init, mpl_myrank, mpl_nproc
  implicit none

  integer,parameter   :: nmaxfile=1000
  integer             :: ioptval,getopt
  character*120       :: carg
  character           :: options*8,copt

  integer             :: ninfile,noutfile,nmodfile,ifile
  character(len=128)  :: odbfile(nmaxfile),outfile(nmaxfile)
  character(len=128)  :: modfile(nmaxfile),modcol(nmaxfile)

  integer             :: myproc,nproc

! 1. Crack options
! ----------------

  call mpl_init()
  myproc = mpl_myrank()
   nproc = mpl_nproc ()

  data options/'m:i:r:c:'/

! Set default values
  ninfile=0  ; noutfile=0 ; nmodfile=0

  do
    ioptval=getopt(options,carg)
    carg=trim(carg)
    copt=char(ioptval)

    if (ioptval <=0) exit
    if (copt == 'm')          ninfile  =  ninfile+1
    if (copt == 'm') odbfile( ninfile) = trim(carg)
    if (copt == 'i')         noutfile  = noutfile+1
    if (copt == 'i') outfile(noutfile) = trim(carg)
    if (copt == 'r')         nmodfile  = nmodfile+1
    if (copt == 'r') modfile(nmodfile) = trim(carg)
    if (copt == 'c') modcol (nmodfile) = trim(carg)
  enddo

! Some QC on options
  if (ninfile==0.or.noutfile==0) then
     write(6,*)'Usage: odb2ifsreports_era -m inputodb -i outputodb'
     call abort()
  endif

! Open external model files, if any required
  if (nmodfile>0) call ini_merge_model(modfile,modcol,nmodfile)

  call odb_start()

  do ifile=myproc,min(ninfile,noutfile),nproc ! Round-robin, "my" pools only
     call expand_odb(odbfile(ifile),outfile(ifile))
  enddo

! Clean up 
  if (nmodfile>0) call end_merge_model

#endif
end program odb2ifsreports

!=========================================================================================

# ifdef ODB_API_SUPPORT
subroutine expand_odb(odbfile,outfile)
  use odb2
  use report_template
  use merge_model_info
  implicit none

  character(len=*), intent(in) :: odbfile,outfile

  type (todb2)                   :: odbin,odbout
  integer                        :: ncol,nout,nhead,iread,i,j,jrow,nrow
  character(len=128),allocatable :: cname(:),outcols(:)
  integer,allocatable            :: icolmap(:)
  logical,allocatable            :: limport(:)

  integer                        :: irpt   ,ient   ,ivar ,ippc
  integer                        :: reptype,entryno,varno,ppcode
  character(len=6)               :: cin

  real*8,allocatable             :: xdata(:),xrept(:,:)
  type (rtemplate)               :: rtemp


! Open output file and set up its schema 
  nout=100 ; allocate(outcols(nout)) ! make nout sufficiently large
  call out_columns(outcols,nhead,nout)

  call odb2_open(odbout,outfile,status='w')
  call odb2_set_columns(odbout,nout,outcols)

! Open input file
  call odb2_open(odbin,odbfile,status='r')
  call odb2_get(odbin,ncol=ncol)
     allocate(cname(ncol))
     call odb2_get(odbin,ncol=ncol,cname=cname)

! Find column indices for quantities that you need
  irpt=find_column(odbin,   "reportype@hdr" )
  ient=find_column(odbin,     "entryno@body")
  ivar=find_column(odbin,       "varno@body")
  ippc=find_column(odbin, "ppcode@conv_body")

  allocate(icolmap(ncol),limport(nout))
  limport(:)=.false.
  write(6,'(a)')"Disregard the following input columns:"
  do i=1,ncol
     icolmap(i)=find_column(odbout,trim(cname(i)))
     if(icolmap(i)/=0)limport(icolmap(i))=.true.
     if(icolmap(i)==0)write(6,'(i3,10x,a)')i-1,trim(cname(i))
  enddo
  write(6,*)

  write(6,'(a)')"Create the following output columns:"
  do i=1,nout
     cin="<null>" ; if(limport(i)) cin="Import"
     write(6,'(i3,x,a7,2x,a)')i-1,cin,trim(outcols(i))
  enddo
  deallocate(limport)

! Find column indices that relate to collocated model info
  call find_merge_model_index(odbin)

  iread=1 ; nrow=0
  allocate(xdata(ncol))
  do
     call odb2_read (odbin,xdata,ncol,iread) ; if(iread==0) exit
     call merge_model(xdata,ncol)  ! in case required: merge model info 
     reptype=xdata(irpt)
     entryno=xdata(ient)

   ! Start of a new report
     if (entryno==1) then
      ! First write out previous report
        if (nrow/=0) call odb2_write(odbout,xrept,nout,nrow)

      ! Create new template for this reportype
        call create_template(reptype,rtemp,nrow)
      ! if (nrow==0) write(6,*)'Skip reportype: ',reptype
        if (nrow==0) cycle

        if (allocated(xrept)) deallocate(xrept) 
            allocate (xrept(nout,nrow))
        call odb2_set_undefined(odbout,xrept,nout,nrow)

      ! Fill header elements for all rows
        do i=1,ncol
           if (icolmap(i)/=0.and.icolmap(i)<=nhead) &
            &  xrept(icolmap(i),1:nrow)=xdata(i)
        enddo

      ! Fill entryno,varno and ppcode for all rows
        do i=1,nrow
          call default_varno_ppcode(rtemp,i,varno,ppcode)
          xrept(icolmap(ient),i)=i
          xrept(icolmap(ivar),i)=varno
          xrept(icolmap(ippc),i)=ppcode
        enddo
     endif

   ! Find row in the report template
     if (nrow==0) cycle
     varno =xdata(ivar)
     ppcode=xdata(ippc)
     jrow=report_entryo(rtemp,varno,ppcode) ; if(jrow==0) cycle

   ! Fill body elements, and check that hdr elements are consistent
     do i=1,ncol
        j=icolmap(i) ; if(j==0) cycle
        if (j>nhead .and. i/=ient) xrept(j,jrow)=xdata(i)
        if (j<nhead .and. xdata(i)/=xrept(j,jrow)) then
              write(6,*)"Inconsistent hdr data in report"
              call abort()
        endif
     enddo

   ! Upgrade ppcode in case of a surface pressure observation
   ! Possibly not required, but leave for now
     if (varno==110.and.ppcode==1) then
        do i=1,nrow
           if(xrept(icolmap(ivar),i)/=110) &
            & xrept(icolmap(ippc),i) =1
        enddo
     endif

  enddo

! Write out last report
  if(nrow/=0) call odb2_write(odbout,xrept,nout,nrow)

! ----------------
! 3 Finish off

  call odb2_close(odbin )
  call odb2_close(odbout)
  call merge_model_stats

  deallocate(outcols,cname,icolmap,xdata)

end subroutine expand_odb

!=========================================================================================

subroutine out_columns(cname,nhead,nout)
! any column not in this list will not be imported
! any column in this list but not in the input odb will be set to NULL
  implicit none

  integer            :: nhead,nout
  character(len=128) :: cname(nout)

  integer :: ih,ib
  ih=0 ; ib=0

  ! Hdr level
  ih=ih+1 ; cname(ih)="pk1int:seqno@hdr"
  ih=ih+1 ; cname(ih)="pk1int:reportype@hdr"
  ih=ih+1 ; cname(ih)="pk1int:bufrtype@hdr"
  ih=ih+1 ; cname(ih)="pk1int:subtype@hdr"
  ih=ih+1 ; cname(ih)="pk1int:groupid@hdr"
  ih=ih+1 ; cname(ih)="pk1int:obstype@hdr"
  ih=ih+1 ; cname(ih)="pk1int:codetype@hdr"
  ih=ih+1 ; cname(ih)="pk9real:stalt@hdr"
  ih=ih+1 ; cname(ih)="string:statid@hdr"
  ih=ih+1 ; cname(ih)="pk1int:date@hdr"
  ih=ih+1 ; cname(ih)="pk1int:time@hdr"
  ih=ih+1 ; cname(ih)="pk9real:lat@hdr"
  ih=ih+1 ; cname(ih)="pk9real:lon@hdr"
  ih=ih+1 ; cname(ih)="string:source@hdr"

  ih=ih+1 ; cname(ih)="pk1int:timeseries_index@conv"
  ih=ih+1 ; cname(ih)="pk1int:collection_identifier@conv"
  ih=ih+1 ; cname(ih)="pk1int:unique_identifier@conv"
  ih=ih+1 ; cname(ih)="pk9real:anemoht@conv"
  ih=ih+1 ; cname(ih)="pk9real:baroht@conv"
  ih=ih+1 ; cname(ih)="pk1int:station_type@conv"
  nhead=ih

  ! Body level
  ib=ih
  ib=ib+1 ; cname(ib)="pk1int:entryno@body"
  ib=ib+1 ; cname(ib)="pk9real:obsvalue@body"
  ib=ib+1 ; cname(ib)="pk1int:varno@body"
  ib=ib+1 ; cname(ib)="pk1int:vertco_type@body"
  ib=ib+1 ; cname(ib)="pk9real:vertco_reference_1@body"
  ib=ib+1 ; cname(ib)="pk9real:bias_volatility@body"
  ib=ib+1 ; cname(ib)="pk9real:obs_error@errstat"
  ib=ib+1 ; cname(ib)="pk1int:ppcode@conv_body"

  nout=ib
end subroutine out_columns
#endif
!=========================================================================================
