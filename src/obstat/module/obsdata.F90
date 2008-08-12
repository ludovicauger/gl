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
integer idsta,irsta,irevt,irspe,idflg,idevt,irtyp,idtyp,irins       
integer irlat,irlon,idpre,irtim,idval,ifgdp,iandp,iober,ifger,il1dp 
integer ih1dp,il2dp,ipbgr,ipval,ibcor,idate,istid,ibcctrl
integer iubfg,iwind,inccv,ibent,iafit,ihbhr,isoe,ireo3qc,ibfit,iarfit,ibrfit
integer isigoest,isigbest,isigaest,irsigoest,irsigbest,irsigaest
integer ifov, iansens, ifcsens, icldcover, iqi1, iqi3, ipclear, ioskint, imskint
integer idprl, ielev, iazim
integer idatastream
integer idsta_item,irsta_item,irevt_item,irspe_item,idflg_item, &
   &    idevt_item,irtyp_item,idtyp_item,irins_item      
integer irlat_item,irlon_item,idpre_item,irtim_item,idval_item, &
   &    ifgdp_item,iandp_item,iober_item,ifger_item,il1dp_item
integer ih1dp_item,il2dp_item,ipbgr_item,ipval_item,ibcor_item, &
   &    idate_item,istid_item,ibcctrl_item        
integer iubfg_item,iwind_item,inccv_item,ibent_item,iafit_item, &
   &    ihbhr_item,isoe_item,ireo3qc_item,ibfit_item,iarfit_item,ibrfit_item
integer isigoest_item,isigbest_item,isigaest_item             
integer irsigoest_item,irsigbest_item,irsigaest_item             
integer ifov_item, iansens_item, ifcsens_item, icldcover_item, iqi1_item, iqi3_item
integer ipclear_item, ioskint_item, imskint_item, idatastream_item,ian_sens
integer idprl_item, ielev_item, iazim_item
end module obsdata

!-----------------------------------------------------------------------

 
