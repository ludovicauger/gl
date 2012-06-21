!-----------------------------------------------------------------------

module obsdata         ! holds the definition of the obs data structure 
                       ! and the decoded obs feedback data

implicit none
integer, parameter :: nbfbk=27  ! hard-wired number of feedback items per data
integer, parameter :: nvirtual=6  ! hard-wired number of virtual items per data

integer nbdata                ! number of data items in zfbk
integer nfbkdim               ! first dimension of zfbk (only 1:nbdata used)
real, allocatable :: zfbk(:,:)  ! to hold the data
                                ! when allocated it is zfbk(nfbkdim,nbfbk)
                                ! but only zfbk(1:nbdata,nbfbk) are defined
character(len=10), allocatable :: zstid(:) ! to hold station IDs
                                ! one per line of zfbk

integer nbmess                ! number of data items in zfbmess
integer nfbmessdim            ! first dimension of zfbmess (only 1:nbmess used)
real, allocatable :: zfbmess(:,:)  ! like zfbk with only nbmess lines
                              ! (usually, data from one single message to be
                              !  concatenated with others into zfbk)
character(len=10), allocatable :: zstidmess(:) ! station IDs, 1 per zfbmess line
integer nrobsdim   ! size of robsar CMA subarray
integer ntotrep    ! expected total number of reports
integer ntotchunk  ! expected total number of i/o chunks (=nb of ODB pools)
real(kind=8), allocatable :: robsar(:)  ! CMA observation subarray
real(kind=8), allocatable :: odbdata(:,:)  ! ODB kind=8 buffer


character(len=40) :: cobit(nbfbk+nvirtual)     ! array naming each obs item + virtual items
! list of nbfbk indices in array
! the values of these indices and their comment strings are defined in routine iniglob
integer       irtyp,idtyp,irins,irlat,irlon,idpre,irtim,idval,ifgdp   !  1..9
integer iandp,iober,ifger,il1dp,ih1dp,il2dp,ipbgr,ipval,idsta,irsta   ! 10..19
integer irevt,irspe,idflg,idevt,idspe,ibcor,idate,istid               ! 20..27
integer iubfg,iwind,inccv,ibent,iafit,ivir4                           ! 28..33, virtual

end module obsdata

!-----------------------------------------------------------------------
