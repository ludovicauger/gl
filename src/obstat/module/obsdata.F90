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
integer idsta,irsta,irevt,irspe,idflg,idevt,irtyp,iobtyp,iobsubtyp,idtyp,irins       
integer irlat,irlon,idpre,irtim,idval,ifgdp,iandp,iober,ifger,il1dp 
integer ih1dp,il2dp,ipbgr,ipval,ibcor,idate,istid,ibcctrl          
integer iubfg,iwind,inccv,ibent,iafit,ihbhr,isoe,ireo3qc,ibfit,iarfit,ibrfit,iobsnorm
integer isigoest,isigbest,isigaest,irsigoest,irsigbest,irsigaest
integer ifov, iansens, ifcsens, icldcover, iqi1, iqi3, ipclear, ioskint, imskint
integer idprl, ielev, iazim, ipolarisation
integer idatastream, itbcloud, imodlsm, ireporttype
integer iscanline
integer ifcdp(19),ifcfit(19)
integer icomp_method
integer ifar, imiss, ihits, icorn
integer iobp37, ifgp37
integer idsta_item,irsta_item,irevt_item,irspe_item,idflg_item, &
   &    idevt_item,irtyp_item,iobtyp_item,iobsubtyp_item,idtyp_item,irins_item      
integer irlat_item,irlon_item,idpre_item,irtim_item,idval_item, &
   &    ifgdp_item,iandp_item,iober_item,ifger_item,il1dp_item
integer ih1dp_item,il2dp_item,ipbgr_item,ipval_item,ibcor_item, &
   &    idate_item,istid_item,ibcctrl_item        
integer iubfg_item,iwind_item,inccv_item,ibent_item,iafit_item, &
   &    ihbhr_item,isoe_item,ireo3qc_item,ibfit_item,iarfit_item,ibrfit_item,iobsnorm_item
integer ifcdp_item(19),ifcfit_item(19)
integer icomp_method_item
integer isigoest_item,isigbest_item,isigaest_item             
integer irsigoest_item,irsigbest_item,irsigaest_item          
integer ifov_item, iansens_item, ifcsens_item, icldcover_item, iqi1_item, iqi3_item
integer ipclear_item, ioskint_item, imskint_item, idatastream_item,ian_sens
integer idprl_item, ielev_item, iazim_item,itbcloud_item, imodlsm_item
! These items are applied in case of a user defined feedback input data
integer idflag_act,idflag_pas,idflag_rej,idflag_blk,idflag_rdbrej,idflag_datredu
integer idflag_levredu,idflag_red,idflag_dup,idflag_varqc,idflag_fgchk,iproduct_type
integer idflag_act_item,idflag_pas_item,idflag_rej_item,idflag_blk_item,idflag_rdbrej_item
integer idflag_datredu_item,idflag_levredu_item,idflag_red_item,idflag_dup_item
integer idflag_varqc_item,idflag_fgchk_item,iproduct_type_item
integer ipolarisation_item,ireporttype_item
integer iscanline_item
integer ifar_item, imiss_item, ihits_item, icorn_item
integer iobp37_item, ifgp37_item
! These dummy items are used in case of user defined diagnostics
integer :: newpar_item(10)
integer :: newpar(10)
integer :: idwak(50),idpak(50),idapak(50)
integer :: idwak_item(50),idpak_item(50),idapak_item(50)

integer :: nbactive_statblocks         !These variables are introduced to speed up the statistics computation
integer :: active_statblocks(3000)     ! by restricting the looping on potentially active stat blocks

! temporary solution to identify parameters in GRIB2 messages
integer :: statgribParams(1000) ! Index of statistics Parameters inside GRIB2 messages

integer, allocatable :: odb2sqlidxcol(:)
character(len=64), allocatable :: odb2sqlcolnames(:)
integer :: odb2sqlnbcol

end module obsdata

!-----------------------------------------------------------------------

 
