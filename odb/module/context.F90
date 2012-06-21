MODULE context

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE odbshared, only : dbnamelen, maxvarlen

implicit none

!
!-- A module to remember retrieval contexts between
!   GET*DB and PUT*DB
!

SAVE
PUBLIC

! The following can be turned on via ODB_CTX_DEBUG environment variable
! Set to -1 or myproc=[1..nproc] to turn on more debugging
INTEGER(KIND=JPIM) :: mctx_debug_proc = 0

INTEGER(KIND=JPIM), parameter :: JPCASE_ROBHDR  =  1
INTEGER(KIND=JPIM), parameter :: JPCASE_MOBHDR  =  2

INTEGER(KIND=JPIM), parameter :: JPCASE_ROBODY  =  3
INTEGER(KIND=JPIM), parameter :: JPCASE_MOBODY  =  4

INTEGER(KIND=JPIM), parameter :: JPCASE_SATHDR  =  5
INTEGER(KIND=JPIM), parameter :: JPCASE_SATBODY =  6

INTEGER(KIND=JPIM), parameter :: JPCASE_SATPRED =  7

INTEGER(KIND=JPIM), parameter :: JPCASE_ROBSU   =  8
INTEGER(KIND=JPIM), parameter :: JPCASE_MOBSU   =  9

INTEGER(KIND=JPIM), parameter :: JPCASE_ROBDDR  = 10

INTEGER(KIND=JPIM), parameter :: JPMAXCASE = 10

INTEGER(KIND=JPIM), parameter :: JP_TSTAMP_ADDVIEW = 1
INTEGER(KIND=JPIM), parameter :: JP_TSTAMP_SELECT  = 2
INTEGER(KIND=JPIM), parameter :: JP_TSTAMP_GET     = 3
INTEGER(KIND=JPIM), parameter :: JP_TSTAMP_PUT     = 4
INTEGER(KIND=JPIM), parameter :: JPMAX_TSTAMP = 4

TYPE context_t
!--  SEQUENCE
  CHARACTER(len=maxvarlen) :: name            ! the view name
  INTEGER(KIND=JPIM)                :: handle          ! the unique view handle (when implemented)
  logical                  :: execute         ! will the view be really executed (SELECTed)
  logical                  :: processed       ! has data been collected for this view ?
  logical                  :: putdb           ! flag whether to put data back to database at all
  logical                  :: swapout         ! after use, swapout tables associated with the view 
  logical                  :: swapout_save    ! If .T., will also save the swapped out data
  INTEGER(KIND=JPIM)                :: get_count       ! No. of ODB_get()'s performed
  INTEGER(KIND=JPIM)                :: put_count       ! No. of ODB_put()'s performed
  INTEGER(KIND=JPIM)                :: shared_index    ! view shares (internal) indices with another view
  INTEGER(KIND=JPIM)                :: shared_array    ! array is not to be allocated, but referred via ptr (=>)
  INTEGER(KIND=JPIM)                :: mlnkh2b         ! create MLNKH2B-vector with a view specified here
  INTEGER(KIND=JPIM)                :: ncase           ! array to be allocated (ROBHDR, MOBHDR, ...)
  INTEGER(KIND=JPIM)                :: nra             ! current no. of rows allocated
  INTEGER(KIND=JPIM)                :: nrows           ! current no. of rows in use (<= nra)
  INTEGER(KIND=JPIM)                :: ncols           ! current no. of cols in use
  INTEGER(KIND=JPIM)                :: nghost          ! Additional "ghost" columns that are not part of the view
  INTEGER(KIND=JPIM)                :: kset            ! kset
  INTEGER(KIND=JPIM)                :: tslot           ! time slot
  INTEGER(KIND=JPIM)                :: obstype         ! obs. type
  INTEGER(KIND=JPIM)                :: codetype        ! code type
  INTEGER(KIND=JPIM)                :: sensor          ! sensor number
  INTEGER(KIND=JPIM)                :: hdr_min         ! minimum hdr row (#hdr)
  INTEGER(KIND=JPIM)                :: hdr_max         ! maximum hdr row (#hdr)
  INTEGER(KIND=JPIM)                :: all             ! all = 1 : ECMASCR => ECMA ; all=0 : ECMA => CCMA
  REAL(KIND=JPRB), POINTER          :: mdbaddr(:)      ! Fixed addresses to the MDB-pointers
  logical, POINTER         :: colget(:)       ! get only the column (indices) that have value of .TRUE.
  logical, POINTER         :: colput(:)       ! put back only the column (indices) that have value of .TRUE.
  CHARACTER(len=maxvarlen), POINTER :: fetch_col(:)  ! Columns to be fetched; say 'seqno@hdr' (default=ALL)
  CHARACTER(len=maxvarlen), POINTER :: update_col(:) ! Columns to be updated; say 'seqno@hdr' (now automatique)
  CHARACTER(len=maxvarlen), POINTER :: colnames(:)   ! Column names (known after the first ODB_select())
  CHARACTER(len=maxvarlen), POINTER :: mdbnames(:)   ! Equivalent MDBxxx-names of colnames(:)
  character(len=8)         :: cdate(JPMAX_TSTAMP) ! Date : 1=created, 2=last select, 3=last get, 4=last put
  character(len=10)        :: ctime(JPMAX_TSTAMP) ! Time : 1=created, 2=last select, 3=last get, 4=last put
END TYPE context_t

TYPE ctx_t
!--  SEQUENCE
  INTEGER(KIND=JPIM)                :: master         ! Master view no. (normally #1)
  INTEGER(KIND=JPIM)                :: hashid         ! Hash id returned by the ctxreg()
  INTEGER(KIND=JPIM)                :: version        ! Version no. (say NUPTRA etc. or 1,2,3th version)
  character(len=dbnamelen) :: dbname         ! Database in concern
  character(len=maxvarlen) :: retrieval      ! Retrieval in concern
  character(len=maxvarlen) :: PEvar          ! PE-variable in some rare cases
  logical                  :: activated      ! Has addview been executed ?
  logical                  :: needs_poolmask ! Whether poolmasking is applicable at all
  INTEGER(KIND=JPIM)                :: poolno         ! Pool number in concern (typically -1)
  INTEGER(KIND=JPIM)                :: replicate_PE   ! Data replication across PEs
  INTEGER(KIND=JPIM)                :: numview        ! No. of views in retrieval
  TYPE(context_t), POINTER :: view(:)        ! List of contexts
END TYPE ctx_t

INTEGER(KIND=JPIM) :: NMAXCTX     = 301 ! Overrideable via "ODB_MAXCTX" upon init
INTEGER(KIND=JPIM) :: NMAXCTX_ALLOC = 0 ! Allocated size (1st dimension) of ctx(:,:) table below

TYPE(ctx_t), allocatable :: ctx(:,:)

CONTAINS

#define STR7 7

FUNCTION case2str(icase) RESULT(str)
implicit none
INTEGER(KIND=JPIM), intent(in) :: icase
character(len=STR7) str
character(len=STR7), save :: names(JPMAXCASE) = (/ &
   'ROBHDR ', &
   'MOBHDR ', &
   'ROBODY ', &
   'MOBODY ', &
   'SATHDR ', &
   'SATBODY', &
   'SATPRED', &
   'ROBSU  ', &
   'MOBSU  ', &
   'ROBDDR ' /)
if (icase >= 1 .and. icase <= JPMAXCASE) then
  str = names(icase)
else
  str = ' '
endif
END FUNCTION case2str

END MODULE context
