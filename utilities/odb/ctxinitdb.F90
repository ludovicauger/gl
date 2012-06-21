SUBROUTINE ctxinitdb(cdname, cdretr, kversion)

#include "tsmbkind.h"

USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
 &  JPCASE_ROBHDR, JPCASE_MOBHDR, JPCASE_MOBODY, JPCASE_ROBODY, &
 &  JPCASE_SATHDR, JPCASE_SATPRED

implicit none
character(len=*), intent(in) :: cdname, cdretr
INTEGER_M, intent(in) :: kversion

INTEGER_M :: idctx

#include "inumtdef.h"

if (.not.allocated(ctx)) then
  CALL obsproc_init(0, .FALSE.)
  call util_igetenv('ODB_MAXCTX', NMAXCTX, NMAXCTX_ALLOC)
  if (mod(NMAXCTX_ALLOC,2) == 0) NMAXCTX_ALLOC = NMAXCTX_ALLOC + 1
  allocate(ctx(NMAXCTX_ALLOC,inumt))
  do it=1,inumt
    do idctx=1,NMAXCTX_ALLOC
      ctx(idctx,it)%master       =  1
      ctx(idctx,it)%hashid       = -1
      ctx(idctx,it)%version      = -1
      ctx(idctx,it)%dbname       = ' '
      ctx(idctx,it)%retrieval    = ' '
      ctx(idctx,it)%PEvar        = ' '
      ctx(idctx,it)%activated    = .FALSE.
      ctx(idctx,it)%poolno       = -1
      ctx(idctx,it)%replicate_PE =  0
      ctx(idctx,it)%numview      =  0
      nullify(ctx(idctx,it)%view)
    enddo
  enddo
  NMAXCTX = 0
endif

!
!== Initialize retrievals i.e. map them to view(s)
!

idctx = NMAXCTX

!== Retrieval "MANDALAY"

if (cdretr == 'MANDALAY') then
  CALL next_context('MANDALAY', version=0)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'mandalay'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MANDALAY', version=1)
  do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'manda_laelalo'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
  enddo

  CALL next_context('MANDALAY', version=8)
  do it=1,inumt
      ctx(idctx,it)%view(1)%name = 'manda_update'
      ctx(idctx,it)%view(1)%ncase = JPCASE_ROBODY
      allocate(ctx(idctx,it)%view(1)%update_col(1))
      ctx(idctx,it)%view(1)%update_col(1) = 'subtype@hdr'
  enddo

  CALL next_context('MANDALAY', version=9, nviews=4)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'manda_gene_hdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'manda_gene_hdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.
    ctx(idctx,it)%view(2)%shared_index = 1
    ctx(idctx,it)%view(2)%mlnkh2b = 4

    ctx(idctx,it)%view(3)%name = 'manda_gene_body'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'manda_gene_body'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo

else if (cdretr == 'FCQ') then
  CALL next_context('FCQ',kversion, nviews=4)  ! French O/I only
  do it=1,inumt

    write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'fcq_robhdr_',kversion
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'fcq_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'fcq_robody_',kversion
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'fcq_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo

else if (cdretr == 'EXTRTOVS') then
  CALL next_context('EXTRTOVS', version=0, nviews=4)  ! French O/I only
  do it=1,inumt

    ctx(idctx,it)%view(1)%name = 'extrtovs_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'extrtovs_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1

    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    ctx(idctx,it)%view(3)%name = 'extrtovs_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'extrtovs_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo

elseif (cdretr == 'SMALL') then
  CALL next_context('SMALL', version=0)
  do it=1,inumt
    ctx(idctx,it)%view(1)%name = 'small'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    allocate(ctx(idctx,it)%view(1)%update_col(2))
    ctx(idctx,it)%view(1)%update_col(1) = 'trlat@hdr'
    ctx(idctx,it)%view(1)%update_col(1) = 'trlon@hdr'
  enddo

elseif (cdretr == 'MONITOR')  then
  CALL next_context('MONITOR',version=0,nviews=5)
  do it=1,inumt

    ctx(idctx,it)%view(1)%name = 'moni_loco'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'moni_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1

    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    ctx(idctx,it)%view(3)%name = 'moni_wagon'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'moni_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index = 3      ! ..., but use/share data from view#3

    ctx(idctx,it)%view(5)%name = 'moni_loco_rad'
    ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
  enddo

else if (cdretr == 'OBSTAT') then
  CALL next_context('OBSTAT',version=0, nviews=4)  ! French O/I only
  do it=1,inumt

    write(ctx(idctx,it)%view(1)%name,'(a,i1)') 'obstat_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'obstat_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    write(ctx(idctx,it)%view(3)%name,'(a,i1)') 'obstat_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'obstat_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3
  enddo


else if (cdretr == 'CYCLE_BIASPREP') then
  CALL next_context('CYCLE_BIASPREP', version=0, nviews=6)  ! French O/I only
  do it=1,inumt

    ctx(idctx,it)%view(1)%name = 'cycle_biasprep_robhdr'
    ctx(idctx,it)%view(1)%ncase = JPCASE_ROBHDR
    ctx(idctx,it)%view(2)%name = 'cycle_biasprep_mobhdr'
    ctx(idctx,it)%view(2)%ncase = JPCASE_MOBHDR
    ctx(idctx,it)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(2)%shared_index = 1      ! ..., but use/share data from view#1

    ctx(idctx,it)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

    ctx(idctx,it)%view(3)%name = 'cycle_biasprep_robody'
    ctx(idctx,it)%view(3)%ncase = JPCASE_ROBODY
    ctx(idctx,it)%view(4)%name = 'cycle_biasprep_mobody'
    ctx(idctx,it)%view(4)%ncase = JPCASE_MOBODY
    ctx(idctx,it)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
    ctx(idctx,it)%view(4)%shared_index =3       ! ..., but use/share data from view#3

    ctx(idctx,it)%view(5)%name = 'cycle_biasprep_sathdr'
    ctx(idctx,it)%view(5)%ncase = JPCASE_SATHDR
    ctx(idctx,it)%view(6)%name = 'cycle_biasprep_satpred'
    ctx(idctx,it)%view(6)%ncase = JPCASE_SATPRED
  enddo

endif

!== Set the actual value of contexts to "NMAXCTX"

NMAXCTX = idctx

CONTAINS

SUBROUTINE init_views()
!-- Initialize the retrieval view elements into reasonable defaults
implicit none
INTEGER_M jj
do it=1,inumt
  allocate(ctx(idctx,it)%view(ctx(idctx,it)%numview))
  do jj=1,ctx(idctx,it)%numview
    ctx(idctx,it)%view(jj)%name = ' '
    ctx(idctx,it)%view(jj)%handle = 0
    ctx(idctx,it)%view(jj)%execute = .TRUE.
    ctx(idctx,it)%view(jj)%processed = .FALSE.
    ctx(idctx,it)%view(jj)%cancel = .FALSE.
    ctx(idctx,it)%view(jj)%putdb = .TRUE.
    ctx(idctx,it)%view(jj)%swapout = .FALSE.
    ctx(idctx,it)%view(jj)%get_count = 0
    ctx(idctx,it)%view(jj)%put_count = 0
    ctx(idctx,it)%view(jj)%shared_index = 0
    ctx(idctx,it)%view(jj)%shared_array = 0
    ctx(idctx,it)%view(jj)%mlnkh2b = 0
    ctx(idctx,it)%view(jj)%mlnkh2sat = 0
    ctx(idctx,it)%view(jj)%ncase = 0
    ctx(idctx,it)%view(jj)%nra = 0
    ctx(idctx,it)%view(jj)%nrows = 0
    ctx(idctx,it)%view(jj)%ncols = 0
    ctx(idctx,it)%view(jj)%nghost = 0
    ctx(idctx,it)%view(jj)%kset = MDIDB
    ctx(idctx,it)%view(jj)%tslot = MDIDB
    ctx(idctx,it)%view(jj)%obstype = MDIDB
    ctx(idctx,it)%view(jj)%codetype = MDIDB
    ctx(idctx,it)%view(jj)%hdr_min = MDIDB
    ctx(idctx,it)%view(jj)%hdr_max = MDIDB
    ctx(idctx,it)%view(jj)%all = MDIDB
    ctx(idctx,it)%view(jj)%cdate(:) =   '      -1'
    ctx(idctx,it)%view(jj)%ctime(:) = '        -1'
    ctx(idctx,it)%view(jj)%update_col_flip = .FALSE. ! Reverse update_col's from update to non-update
    nullify(ctx(idctx,it)%view(jj)%colput)
    nullify(ctx(idctx,it)%view(jj)%colnames)
    nullify(ctx(idctx,it)%view(jj)%mdbnames)
    nullify(ctx(idctx,it)%view(jj)%update_col)
    ctx(idctx,it)%view(jj)%saveidx%npools = 0
    nullify(ctx(idctx,it)%view(jj)%saveidx%mypoolids)
    nullify(ctx(idctx,it)%view(jj)%saveidx%nrows)
    nullify(ctx(idctx,it)%view(jj)%saveidx%ncols)
    nullify(ctx(idctx,it)%view(jj)%saveidx%nstart_pos)
    nullify(ctx(idctx,it)%view(jj)%saveidx%indices)
 enddo
enddo
END SUBROUTINE init_views

SUBROUTINE next_context(retrieval, version, nviews)
implicit none
character(len=*), intent(in) :: retrieval
INTEGER_M       , intent(in), OPTIONAL :: version, nviews
INTEGER_M rc, iversion
idctx = idctx + 1
if (idctx > NMAXCTX_ALLOC) then
  CALL abortdb('CTXINITDB', &
               'Context id out of bounds for retr="'//trim(retrieval)// &
               '". Allocated NMAXCTX in retcode.', NMAXCTX_ALLOC)
endif
if (present(version)) then
  iversion = version
else
  iversion = 0
endif
!== Registration of the new context
CALL ctxreg(cdname, retrieval, iversion, idctx, rc)
if (rc < 0) then
  CALL abortdb('CTXINITDB', &
               'Registration failed for retr="'//trim(retrieval)//'"', rc)
endif
do it=1,inumt
  ctx(idctx,it)%hashid = rc
  ctx(idctx,it)%version = iversion
  ctx(idctx,it)%dbname = cdname
  ctx(idctx,it)%retrieval = retrieval
  if (present(nviews)) then
    ctx(idctx,it)%numview = nviews
  else
    ctx(idctx,it)%numview = 1
  endif
  if (ctx(idctx,it)%numview > JPMAXSIMVIEWS) then
    CALL abortdb('CTXINITDB','Too many views for retrieval "'&
                 //trim(retrieval)//'". Current maximum in return code.',&
                 JPMAXSIMVIEWS)
  endif
enddo
CALL init_views()
END SUBROUTINE next_context

END SUBROUTINE ctxinitdb
