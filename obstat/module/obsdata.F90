!-----------------------------------------------------------------------

module obsdata         ! holds the definition of the obs data structure 
                       ! and the decoded obs feedback data

implicit none
integer, parameter :: nbfbk_real=20 ! hard-wired number of feedback real items per data
integer, parameter :: nbfbk_int=7   ! hard-wired number of feedback integer items per data
integer, parameter :: nvirtual=6    ! hard-wired number of virtual items per data

integer nbdata                ! number of data items in mfbk/afbk
integer nfbkdim               ! first dimension of mfbk/afbk (only 1:nbdata used)
integer, allocatable :: mfbk(:,:)  ! to hold the data
real,    allocatable :: rfbk(:,:)  ! to hold the data
                                   ! when allocated it is rfbk(nfbkdim,nbfbk)
                                   ! but only rfbk(1:nbdata,nbfbk) are defined
character(len=10), allocatable :: chstid(:) ! to hold station IDs
                                            ! one per line of rfbk

integer nbmess                ! number of data items in rfbmess
integer nfbmessdim            ! first dimension of rfbmess (only 1:nbmess used)
integer, allocatable :: mfbmess(:,:)  ! like rfbk with only nbmess lines
real,    allocatable :: rfbmess(:,:)  ! like rfbk with only nbmess lines
                              ! (usually, data from one single message to be
                              !  concatenated with others into rfbk)
character(len=10), allocatable :: chstidmess(:) ! station IDs, 1 per rfbmess line
integer nrobsdim   ! size of robsar CMA subarray
integer ntotrep    ! expected total number of reports
integer ntotchunk  ! expected total number of i/o chunks (=nb of ODB pools)
real(kind=8), allocatable :: robsar(:)  ! CMA observation subarray


character(len=40) :: cobit(nbfbk_real+nbfbk_int+nvirtual)     ! array naming each obs item + virtual items
! list of nbfbk indices in array
! the values of these indices and their comment strings are defined in routine iniglob
integer idsta,irsta,irevt,irspe,idflg,idevt,ivirt,irtyp,idtyp,irins   !  1..10
integer irlat,irlon,idpre,irtim,idval,ifgdp,iandp,iober,ifger,il1dp   ! 11..20
integer ih1dp,il2dp,ipbgr,ipval,ibcor,idate,istid                     ! 20..27
integer iubfg,iwind,inccv,ibent,iafit,ihbhr                           ! 28..33, virtual

end module obsdata

!-----------------------------------------------------------------------

 
