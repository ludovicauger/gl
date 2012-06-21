!-----------------------------------------------------------------------


module obsdata         ! holds the definition of the obs data structure 
                       ! and the decoded obs feedback data

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli           Add sigma_o, _b, _a, and press_rl

implicit none

integer nbdata                ! number of data items in rfbk/mfbk
integer nfbkdim               ! first dimension of rfbk/mfbk (only 1:nbdata used)
integer nbfbk_real, nbfbk_int, nvirtual ! number of real, integer and
                          ! virtual items in rfbk, mfbk and local arrays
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


character(len=40), allocatable :: cobit(:)   ! array naming each obs item + virtual items
! list of nbfbk indices in array
! the values of these indices and their comment strings are defined in routine iniglob
integer, allocatable :: ifbkloc(:) ! ifbkloc links the item number 
  ! with the location in the rfbk and mfbk files
integer, allocatable :: isqlloc(:) ! isqlloc links the item number 
  ! with the location in the sql request
integer idsta,irsta,irevt,irspe,idflg,idevt,irtyp,idtyp,irins   !  1..10
integer irlat,irlon,idpre,irtim,idval,ifgdp,iandp,iober,ifger,il1dp   ! 11..20
integer ih1dp,il2dp,ipbgr,ipval,ibcor,idate,istid,ibcctrl,idprl       ! 20..28
integer iubfg,iwind,inccv,ibent,iafit,ihbhr,isoe,ibfit,iarfit,ibrfit  ! 29..38
integer isigoest,isigbest,isigaest,ifov, ian_sens,ielev,iazim         ! 39..48
end module obsdata

!-----------------------------------------------------------------------

 
