MODULE context

#include "tsmbkind.h"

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
INTEGER_M :: mctx_debug_proc = 0

INTEGER_M, parameter :: JPCASE_ROBHDR  =  1
INTEGER_M, parameter :: JPCASE_MOBHDR  =  2

INTEGER_M, parameter :: JPCASE_ROBODY  =  3
INTEGER_M, parameter :: JPCASE_MOBODY  =  4

INTEGER_M, parameter :: JPCASE_SATHDR  =  5
INTEGER_M, parameter :: JPCASE_SATBODY =  6

INTEGER_M, parameter :: JPCASE_SATPRED =  7
INTEGER_M, parameter :: JPCASE_SATSLEV =  8
INTEGER_M, parameter :: JPCASE_SATMLEV =  9

INTEGER_M, parameter :: JPCASE_ROBSU   = 10
INTEGER_M, parameter :: JPCASE_MOBSU   = 11

INTEGER_M, parameter :: JPCASE_ROBDDR  = 12

INTEGER_M, parameter :: JPMAXCASE = 12

INTEGER_M, parameter :: JP_TSTAMP_ADDVIEW = 1
INTEGER_M, parameter :: JP_TSTAMP_SELECT  = 2
INTEGER_M, parameter :: JP_TSTAMP_GET     = 3
INTEGER_M, parameter :: JP_TSTAMP_PUT     = 4
INTEGER_M, parameter :: JPMAX_TSTAMP = 4

TYPE save_index_t
  SEQUENCE
  INTEGER_M :: npools
  INTEGER_M, POINTER :: mypoolids(:)
  INTEGER_M, POINTER :: nrows(:)
  INTEGER_M, POINTER :: ncols(:)
  INTEGER_M, POINTER :: nstart_pos(:)
  INTEGER_M, POINTER :: indices(:,:)
END TYPE save_index_t

TYPE context_t
  SEQUENCE
  CHARACTER(len=maxvarlen) :: name            ! the view name
  INTEGER_M                :: handle          ! the unique view handle (when implemented)
  logical                  :: execute         ! will the view be really executed (SELECTed)
  logical                  :: processed       ! has data been collected for this view ?
  logical                  :: putdb           ! flag whether to put data back to database at all
  logical                  :: swapout         ! after use, swapout tables associated with the view 
  logical                  :: swapout_save    ! If .T., will also save the swapped out data
  INTEGER_M                :: get_count       ! No. of ODB_get()'s performed
  INTEGER_M                :: put_count       ! No. of ODB_put()'s performed
  INTEGER_M                :: shared_index    ! view shares (internal) indices with another view
  INTEGER_M                :: shared_array    ! array is not to be allocated, but referred via ptr (=>)
  INTEGER_M                :: mlnkh2b         ! create MLNKH2B-vector with a view specified here
  INTEGER_M                :: mlnkh2sat       ! create MLNKH2SAT-vector with a view specified here
  INTEGER_M                :: ncase           ! array to be allocated (ROBHDR, MOBHDR, ...)
  INTEGER_M                :: nra             ! current no. of rows allocated
  INTEGER_M                :: nrows           ! current no. of rows in use (<= nra)
  INTEGER_M                :: ncols           ! current no. of cols in use
  INTEGER_M                :: nghost          ! Additional "ghost" columns that are not part of the view
  INTEGER_M                :: kset            ! kset
  INTEGER_M                :: tslot           ! time slot
  INTEGER_M                :: obstype         ! obs. type
  INTEGER_M                :: codetype        ! code type
  INTEGER_M                :: sensor          ! sensor number
  INTEGER_M                :: hdr_min         ! minimum hdr row (#hdr)
  INTEGER_M                :: hdr_max         ! maximum hdr row (#hdr)
  INTEGER_M                :: all             ! all = 1 : ECMASCR => ECMA ; all=0 : ECMA => CCMA
  logical, POINTER         :: colget(:)       ! get only the column (indices) that have value of .TRUE.
  logical, POINTER         :: colput(:)       ! put back only the column (indices) that have value of .TRUE.
  CHARACTER(len=maxvarlen), POINTER :: fetch_col(:)  ! Columns to be fetched; say 'seqno@hdr' (default=ALL)
  CHARACTER(len=maxvarlen), POINTER :: update_col(:) ! Columns to be updated; say 'seqno@hdr' (now automatique)
  CHARACTER(len=maxvarlen), POINTER :: colnames(:)   ! Column names (known after the first ODB_select())
  CHARACTER(len=maxvarlen), POINTER :: mdbnames(:)   ! Equivalent MDBxxx-names of colnames(:)
  character(len=8)         :: cdate(JPMAX_TSTAMP) ! Date : 1=created, 2=last select, 3=last get, 4=last put
  character(len=10)        :: ctime(JPMAX_TSTAMP) ! Time : 1=created, 2=last select, 3=last get, 4=last put
  TYPE(save_index_t)       :: saveidx         ! Saved indices
END TYPE context_t

TYPE ctx_t
  SEQUENCE
  INTEGER_M                :: master         ! Master view no. (normally #1)
  INTEGER_M                :: hashid         ! Hash id returned by the ctxreg()
  INTEGER_M                :: version        ! Version no. (say NUPTRA etc. or 1,2,3th version)
  character(len=dbnamelen) :: dbname         ! Database in concern
  character(len=maxvarlen) :: retrieval      ! Retrieval in concern
  character(len=maxvarlen) :: PEvar          ! PE-variable in some rare cases
  logical                  :: activated      ! Has addview been executed ?
  logical                  :: needs_poolmask ! Whether poolmasking is applicable at all
  INTEGER_M                :: poolno         ! Pool number in concern (typically -1)
  INTEGER_M                :: replicate_PE   ! Data replication across PEs
  INTEGER_M                :: numview        ! No. of views in retrieval
  TYPE(context_t), POINTER :: view(:)        ! List of contexts
END TYPE ctx_t

INTEGER_M :: NMAXCTX     = 301 ! Overrideable via "ODB_MAXCTX" upon init
INTEGER_M :: NMAXCTX_ALLOC = 0 ! Allocated size (1st dimension) of ctx(:,:) table below

TYPE(ctx_t), allocatable :: ctx(:,:)

CONTAINS

FUNCTION case2str(icase) RESULT(str)
implicit none
INTEGER_M, intent(in) :: icase
character(len=7) str
character(len=len(str)), save :: names(JPMAXCASE) = (/ &
   'ROBHDR ', &
   'MOBHDR ', &
   'ROBODY ', &
   'MOBODY ', &
   'SATHDR ', &
   'SATBODY', &
   'SATPRED', &
   'SATSLEV', &
   'SATMLEV', &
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
