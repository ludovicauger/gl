SUBROUTINE ctxinitdb(cdname, cdretr, kversion)

#include "tsmbkind.h"

USE yomdb
USE context, only : ctx, NMAXCTX, NMAXCTX_ALLOC, &
 JPCASE_ROBHDR, JPCASE_MOBHDR, JPCASE_MOBODY, JPCASE_ROBODY

implicit none
character(len=*), intent(in) :: cdname, cdretr
INTEGER_M, intent(in) :: kversion

INTEGER_M :: idctx, j, isize

if (.not.allocated(ctx)) then
  CALL obsproc_init(0, .FALSE.)
  call util_igetenv('ODB_MAXCTX', NMAXCTX, NMAXCTX_ALLOC)
  allocate(ctx(NMAXCTX_ALLOC))
  do j=1,NMAXCTX_ALLOC
    ctx(j)%master       =  1
    ctx(j)%hashid       = -1
    ctx(j)%version      = -1
    ctx(j)%dbname       = ' '
    ctx(j)%retrieval    = ' '
    ctx(j)%PEvar        = ' '
    ctx(j)%activated    = .FALSE.
    ctx(j)%poolno       = -1
    ctx(j)%replicate_PE =  0
    ctx(j)%numview      =  0
    nullify(ctx(j)%view)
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
  ctx(idctx)%view(1)%name = 'mandalay'
  ctx(idctx)%view(1)%ncase = JPCASE_ROBODY

else if (cdretr == 'FCQ') then
  CALL next_context('FCQ',kversion, nviews=4)  ! French O/I only

  write(ctx(idctx)%view(1)%name,'(a,i1)') 'fcq_robhdr_',kversion
  ctx(idctx)%view(1)%ncase = JPCASE_ROBHDR
  ctx(idctx)%view(2)%name = 'fcq_mobhdr'
  ctx(idctx)%view(2)%ncase = JPCASE_MOBHDR
  ctx(idctx)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
  ctx(idctx)%view(2)%shared_index = 1      ! ..., but use/share data from view#1
  ctx(idctx)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

  write(ctx(idctx)%view(3)%name,'(a,i1)') 'fcq_robody_',kversion
  ctx(idctx)%view(3)%ncase = JPCASE_ROBODY
  ctx(idctx)%view(4)%name = 'fcq_mobody'
  ctx(idctx)%view(4)%ncase = JPCASE_MOBODY
  ctx(idctx)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
  ctx(idctx)%view(4)%shared_index =3       ! ..., but use/share data from view#3

else if (cdretr == 'EXTRTOVS') then
  CALL next_context('EXTRTOVS', version=0, nviews=4)  ! French O/I only

  ctx(idctx)%view(1)%name = 'extrtovs_robhdr'
  ctx(idctx)%view(1)%ncase = JPCASE_ROBHDR
  ctx(idctx)%view(2)%name = 'extrtovs_mobhdr'
  ctx(idctx)%view(2)%ncase = JPCASE_MOBHDR
  ctx(idctx)%view(2)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
  ctx(idctx)%view(2)%shared_index = 1      ! ..., but use/share data from view#1

  ctx(idctx)%view(2)%mlnkh2b = 4           ! MLNKH2B-creation: Refers to view#4, where MOBODY exists

  ctx(idctx)%view(3)%name = 'extrtovs_robody'
  ctx(idctx)%view(3)%ncase = JPCASE_ROBODY
  ctx(idctx)%view(4)%name = 'extrtovs_mobody'
  ctx(idctx)%view(4)%ncase = JPCASE_MOBODY
  ctx(idctx)%view(4)%execute = .FALSE.     ! Means: Do NOT ODB_get/put with this, ...
  ctx(idctx)%view(4)%shared_index =3       ! ..., but use/share data from view#3
endif

!== Set the actual value of contexts to "NMAXCTX"

NMAXCTX = idctx

CONTAINS

SUBROUTINE init_views()
!-- Initialize the retrieval view elements into reasonable defaults
implicit none
INTEGER_M jj
allocate(ctx(idctx)%view(ctx(idctx)%numview))
do jj=1,ctx(idctx)%numview
  ctx(idctx)%view(jj)%name = ' '
  ctx(idctx)%view(jj)%handle = 0
  ctx(idctx)%view(jj)%execute = .TRUE.
  ctx(idctx)%view(jj)%processed = .FALSE.
  ctx(idctx)%view(jj)%cancel = .FALSE.
  ctx(idctx)%view(jj)%putdb = .TRUE.
  ctx(idctx)%view(jj)%swapout = .FALSE.
  ctx(idctx)%view(jj)%get_count = 0
  ctx(idctx)%view(jj)%put_count = 0
  ctx(idctx)%view(jj)%shared_index = 0
  ctx(idctx)%view(jj)%shared_array = 0
  ctx(idctx)%view(jj)%mlnkh2b = 0
  ctx(idctx)%view(jj)%mlnkh2sat = 0
  ctx(idctx)%view(jj)%ncase = 0
  ctx(idctx)%view(jj)%nra = 0
  ctx(idctx)%view(jj)%nrows = 0
  ctx(idctx)%view(jj)%ncols = 0
  ctx(idctx)%view(jj)%nghost = 0
  ctx(idctx)%view(jj)%kset = MDIDB
  ctx(idctx)%view(jj)%tslot = MDIDB
  ctx(idctx)%view(jj)%obstype = MDIDB
  ctx(idctx)%view(jj)%codetype = MDIDB
  ctx(idctx)%view(jj)%hdr_min = MDIDB
  ctx(idctx)%view(jj)%hdr_max = MDIDB
  ctx(idctx)%view(jj)%all = MDIDB
  ctx(idctx)%view(jj)%cdate(:) =   '      -1'
  ctx(idctx)%view(jj)%ctime(:) = '        -1'
  ctx(idctx)%view(jj)%update_col_flip = .FALSE. ! Reverse update_col's from update to non-update
  nullify(ctx(idctx)%view(jj)%colput)
  nullify(ctx(idctx)%view(jj)%colnames)
  nullify(ctx(idctx)%view(jj)%mdbnames)
  nullify(ctx(idctx)%view(jj)%update_col)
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
ctx(idctx)%hashid = rc
ctx(idctx)%version = iversion
ctx(idctx)%dbname = cdname
ctx(idctx)%retrieval = retrieval
if (present(nviews)) then
  ctx(idctx)%numview = nviews
else
  ctx(idctx)%numview = 1
endif
if (ctx(idctx)%numview > JPMAXSIMVIEWS) then
  CALL abortdb('CTXINITDB','Too many views for retrieval "'&
               //trim(retrieval)//'". Current maximum in return code.',&
               JPMAXSIMVIEWS)
endif
CALL init_views()
END SUBROUTINE next_context

END SUBROUTINE ctxinitdb
