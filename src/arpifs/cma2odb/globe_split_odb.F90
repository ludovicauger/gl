!OPTION! -Nv
SUBROUTINE globe_split_odb(log_io, tslot, kwtmethod, LDprint_obs_distribution_info, &
 & min_obstype_used, max_obstype_used,&
 & obs, number_of_obs,&
 & split_box, number_of_obs_per_box, LDrememba, &
 & box_weight) 

<<<<<<< HEAD:src/odb/cma2odb/globe_split_odb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/globe_split_odb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE parconst, ONLY : ONE_MILLION,NW_LAT, NW_LON, SE_LAT, SE_LON
USE yomkeys, ONLY : JP_KEY_DEST_PROC, &
 & JP_KEY_LON, JP_KEY_LAT, jp_key_seqno, &
 & jp_key_wt 
USE yomparallel, ONLY : COLLECT_NODE, myproc
USE yomstdin, ONLY    : CLUSTER_CHECK
USE yomwt, ONLY       : LWTREMAP
USE yomvirt  , ONLY : vnproc, vnprocA, vnprocB
USE odbsort   , ONLY : keysort

IMPLICIT NONE

!... ODB version on 25-Aug-1999
!      E. Sevault 18-May-2009 : SX9 compiler workaround : switch off 
!                  vectorisation to fix random crash. Loops should be short,
!                  anyhow, for a vector computer.


INTEGER(KIND=JPIM), intent(in)    :: log_io, tslot, kwtmethod
INTEGER(KIND=JPIM), intent(in)    :: min_obstype_used, max_obstype_used
INTEGER(KIND=JPIM), intent(in)    :: number_of_obs
<<<<<<< HEAD:src/odb/cma2odb/globe_split_odb.F90
REAL(KIND=JPRD),    intent(inout) :: obs(:, 0:)
=======
REAL(KIND=JPRD), intent(inout)    :: obs(:, 0:)
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/globe_split_odb.F90
INTEGER(KIND=JPIM), intent(out)   :: split_box(4, vnprocA, vnprocB)
INTEGER(KIND=JPIM), intent(inout) :: number_of_obs_per_box(vnprocA, vnprocB)
logical           , intent(in)    :: LDrememba, LDprint_obs_distribution_info
REAL(KIND=JPRD),    intent(inout) :: box_weight(vnprocA, vnprocB)


! === END OF INTERFACE BLOCK ===

#include "merge_clusters_odb.intfb.h"

INTEGER(KIND=JPIM) :: total_number_of_obs_per_box(vnprocA, vnprocB)
REAL(KIND=JPRD)    :: total_box_weight(vnprocA, vnprocB)
INTEGER(KIND=JPIM) :: error_code, i, j, k, kk, k1, k2
INTEGER(KIND=JPIM) :: dest_proc, key, k_obs, nobs
REAL(KIND=JPRD) :: winc, wsum
REAL(KIND=JPRD) :: wstripA, wstripB
REAL(KIND=JPRD) :: wtotalA, wtotalB(vnprocA)
INTEGER(KIND=JPIM) :: nobsA, nobsB(vnprocA), nobsB_per_lon_box(vnprocB)
INTEGER(KIND=JPIM) :: break_even(vnproc)
INTEGER(KIND=JPIM), allocatable :: obstmp(:,:)
INTEGER(KIND=JPIM) :: next_proc(vnproc)
INTEGER(KIND=JPIM) :: mkey(4)
INTEGER(KIND=JPIM) :: jroc, jeff, ieff, ieffp1, jeff1, jeffp1
REAL(KIND=JPRD) :: mapbox(vnproc,4), ns
REAL(KIND=JPRD) :: ZHOOK_HANDLE
REAL(KIND=JPRD), dimension(4) :: stdev, sumsqr, summa
logical :: LLrememba
INTEGER(KIND=JPIM) :: rocky
rocky(i,j) = (j-1)*vnprocA + i

!**   A schematic concept of the"split_box":

!     1) Determines the N/W & S/E (LAT,LON)-corners of the sorting boxes.
!     2) One box per (destination) processor.
!     3) Global origin (i.e. N/W corner of processor (1,1)) at 
!        North Pole & Greenwich. Coincides with //-IFS definition.
!     4) LAT and LON values temporarely reset to start from
!        (0,0) to span over the range of [0..180] x [0..360],
!        respectively.

! (NW_lat, NW_lon)
!     x - - - - - - - - - - - - - - - - - - - - - - - - x 
!     |                                                 |
!     |                                                 |
!     |                                                 |
!     |                                                 |
!     |                                                 |
!     |                A split box                      |
!     |                                                 |
!     |                                                 |
!     |                                                 |
!     |                                                 |
!     |                                                 |
!     x - - - - - - - - - - - - - - - - - - - - - - - - x 
!                                                (SE_lat, SE_lon)

!-- With LWTREMAP and/or LDrememba being .TRUE., the
!   split boxes most likely are irrelevant ;-(

!**   Setup some total quantities first

IF (LHOOK) CALL DR_HOOK('GLOBE_SPLIT_ODB',0,ZHOOK_HANDLE)

LLrememba = LDrememba
!-- some safeguards
if (COLLECT_NODE > 0) LLrememba = .FALSE.
if (CLUSTER_CHECK) LLrememba = .FALSE.
if (LLrememba .and. tslot == 1) LLrememba = .FALSE.
if (LLrememba .and. sum(number_of_obs_per_box) == 0) LLrememba = .FALSE.

if (myproc == 1.and.LDprint_obs_distribution_info) then
  write(log_io,'(1x,a,3i6)')&
    &'GLOBE_SPLIT_ODB: Geographical sorting: vnprocA & vnprocB, wt-method = ',&
    &vnprocA, vnprocB, kwtmethod
  write(log_io,'(1x,a,2L3,a,i5)')&
    &'                 LDrememba, LLrememba =',LDrememba, LLrememba,&
    &', timeslot = ',tslot
  if (min_obstype_used == max_obstype_used) then
    write(log_io,'(1x,a,i12)')&
    &'             Observation type in concern = ',min_obstype_used
  else
    write(log_io,'(1x,a,i12,a,i12)')&
    &'            Observation type ranges from ',&
    &min_obstype_used,' to ',max_obstype_used
  endif
  write(log_io,'(1x,a,i12)') &
    &'               Number of observations =',number_of_obs
endif

do j=1,vnprocB
  do i=1,vnprocA
    jroc = rocky(i,j)
    mapbox(jroc,1) = i
    mapbox(jroc,2) = j
    if (LLrememba) then
      mapbox(jroc,3) = number_of_obs_per_box(i,j)
      mapbox(jroc,4) = box_weight(i,j)
    else
      mapbox(jroc,3) = 0
      mapbox(jroc,4) = 0
    endif
  enddo
enddo

if (LLrememba) then
!-- The "pick-up" -order: arrange processors so that
!   the ones with least observations (weight & # of obs) will
!   get new obs assigned first
  mkey(1) = 4 ! weight
  mkey(2) = 3 ! # of obs
  CALL keysort(error_code, mapbox, vnproc, multikey=mkey(1:2))
endif

total_number_of_obs_per_box(:,:) = number_of_obs_per_box(:,:)
total_box_weight(:,:) = box_weight(:,:)

split_box(:,:,:) = 0
number_of_obs_per_box(:,:) = 0
box_weight(:,:)  = 0

nobsA = number_of_obs
wtotalA = sum(obs(1:nobsA, jp_key_wt))

if (myproc == 1.and.LDprint_obs_distribution_info) &
  &write(log_io,'(1x,a,f15.2)')'             Total weight (wtotalA) = ',wtotalA


!**   If some node is going to get all data anyway, why bother
!     to go through all that burden below!


if (COLLECT_NODE > 0) then
  dest_proc = COLLECT_NODE
  i = mod(dest_proc-1,vnprocA) + 1
  j = (dest_proc-1)/vnprocA + 1
  split_box(NW_lat,i,j) = 0
  split_box(NW_lon,i,j) = 0
  split_box(SE_lat,i,j) = 180*one_million
  split_box(SE_lon,i,j) = 360*one_million
  number_of_obs_per_box(i,j) = number_of_obs
  box_weight(i,j) = wtotalA

  do k=1,number_of_obs
    obs(k,jp_key_dest_proc) = dest_proc
  enddo

  IF (LHOOK) CALL DR_HOOK('GLOBE_SPLIT_ODB',1,ZHOOK_HANDLE)
  return
endif


if (kwtmethod /= 307) then
   !***  Split with respect to the LAT-direction (vnprocA)
   mkey(1)=jp_key_lat + 1 ! Account for the zeroth column
   mkey(2)=jp_key_lon + 1 ! Account for the zeroth column
   mkey(3)=jp_key_seqno + 1 ! Account for the zeroth column
   CALL keysort(error_code, obs, nobsA, multikey=mkey(1:3))
else ! kwtmethod == 307
   !*** Direct round-robin weight splitting ; the heaviest first
   mkey(1)=-(jp_key_wt + 1) ! Account for the zeroth column
   mkey(2)=jp_key_lat + 1 ! Account for the zeroth column
   mkey(3)=jp_key_lon + 1 ! Account for the zeroth column
   mkey(4)=jp_key_seqno + 1 ! Account for the zeroth column
   CALL keysort(error_code, obs, nobsA, multikey=mkey(1:4))
endif

if (kwtmethod == 307) goto 1307

i = 1
ieff = mapbox(i,1)
jeff = mapbox(i,2)
split_box(NW_lat,ieff,jeff) = 0

wstripA = wtotalA/vnprocA

nobsB(:)   = 0
wtotalB(:) = 0

break_even(:) = 0
wsum = 0
do k=1,nobsA
  winc = obs(k, jp_key_wt)
  wsum = wsum + winc

  if (i < vnprocA .and. wsum > wstripA) then
    break_even(i) = k - 1
!    wsum = 0
    wsum = wsum - wstripA
    i = i + 1
    ieff = mapbox(i,1)
    jeff = mapbox(i,2)
    split_box(NW_lat,ieff,jeff) = obs(k, jp_key_lat)
  endif

  nobsB(i)   = nobsB(i) + 1
  wtotalB(i) = wtotalB(i) + winc
enddo

break_even(vnprocA) = nobsA


!**   Merge observations to belong to the same latitude band
!     where the observation at the break_even -position belongs.
!     Since the match is almost exact, we don't change the actual
!     split_box dimensions.
!     Furthermore, weights are not adjusted.


if ( CLUSTER_CHECK .and. vnprocA > 1.and. nobsA > 0 ) then
  key = jp_key_lat
  CALL merge_clusters_odb(&
   & 'latitude',&
   & log_io, key, vnprocA, -1,&
   & obs, break_even, &
   & nobsB) 
endif


do i=1,vnprocA-1
  jroc = rocky(i,1)
  ieff = mapbox(jroc,1)
  jeff = mapbox(jroc,2)
  jroc = rocky(i+1,1)
  ieffp1 = mapbox(jroc,1)
  split_box(SE_lat,ieff,jeff) = split_box(NW_lat,ieffp1,jeff)
enddo
ieff = mapbox(vnprocA,1)
jeff = mapbox(vnprocA,2)
split_box(SE_lat,ieff,jeff) = 180*one_million

do j=2,vnprocB
  do i=1,vnprocA
    jroc = rocky(i,j)
    ieff = mapbox(jroc,1)
    jeff = mapbox(jroc,2)
    jroc = rocky(i,1)
    jeff1 = mapbox(jroc,2)
    split_box(NW_lat,ieff,jeff) = split_box(NW_lat,ieff,jeff1)
    split_box(SE_lat,ieff,jeff) = split_box(SE_lat,ieff,jeff1)
  enddo
enddo


!**   Continue with the LON-direction (vnprocB); one LAT-strip at a time


number_of_obs_per_box(:,:) = 0

k_obs = 0
do i=1,vnprocA
  k1 = k_obs+1
  k2 = k_obs+nobsB(i)

  j = 1
  jroc = rocky(i,j)
  ieff = mapbox(jroc,1)
  jeff = mapbox(jroc,2)

  if (vnprocB > 1) then
    mkey(1)=jp_key_lon + 1 ! Account for the zeroth column
    CALL keysort(error_code, obs(k1:k2,:),&
     & nobsB(i), multikey=mkey(1:1))
  endif

  wstripB = wtotalB(i)/vnprocB

  split_box(NW_lon,ieff,jeff) = 0

!#ifndef VPP
!  write(log_io,'(1x,a,1x,i4,1x,f15.2,1x,i12,1x,f15.2)')&
!   &'>>> i, wtotalB(i), nobsB(i), wstripB =',&
!   &i, wtotalB(i), nobsB(i), wstripB
!#endif

  dest_proc = (jeff-1)*vnprocA + ieff
  box_weight(ieff,jeff) = 0

  if (vnprocB > 1) then
    nobsB_per_lon_box(:) = 0
    break_even(:) = 0
    wsum = 0
    do k=k1,k2
      winc = obs(k, jp_key_wt)
      wsum = wsum + winc
      
      if (j < vnprocB .and. wsum > wstripB) then
        break_even(j) = k - 1
!        wsum = 0
        wsum = wsum - wstripB
        j = j + 1
        jroc = rocky(i,j)
        ieff = mapbox(jroc,1)
        jeff = mapbox(jroc,2)
        split_box(NW_lon,ieff,jeff) = obs(k, jp_key_lon)
        dest_proc = (jeff-1)*vnprocA + ieff
      endif

      obs(k,jp_key_dest_proc) = dest_proc
 
      nobsB_per_lon_box(j)  = nobsB_per_lon_box(j) + 1
      box_weight(ieff,jeff) = box_weight(ieff,jeff) + winc
    enddo
  else
    nobsB_per_lon_box(j) = nobsB(i)
    box_weight(ieff,jeff) = wtotalB(i)
    obs(k1:k2,jp_key_dest_proc) = dest_proc
  endif

  break_even(vnprocB) = k2


!**   Merge observations to belong to the same longitude box
!     where the observation at the break_even -position belongs.
!     Since the match is almost exact, we don't change the actual
!     split_box dimensions.
!     Furthermore, weights are not adjusted.


  if ( CLUSTER_CHECK .and. vnprocB > 1 .and. nobsB(i) > 0 ) then
    key = jp_key_lon
    CALL merge_clusters_odb(&
     & 'longitude',&
     & log_io, key, vnprocB, jp_key_dest_proc,&
     & obs, break_even,&
     & nobsB_per_lon_box) 
  endif

  do j=1,vnprocB
    jroc = rocky(i,j)
    ieff = mapbox(jroc,1)
    jeff = mapbox(jroc,2)
    number_of_obs_per_box(ieff,jeff) = nobsB_per_lon_box(j)
  enddo

  k_obs = k_obs + nobsB(i)
enddo

do i=1,vnprocA
  do j=1,vnprocB-1
    jroc = rocky(i,j)
    ieff = mapbox(jroc,1)
    jeff = mapbox(jroc,2)
    jroc = rocky(i,j+1)
    jeffp1 = mapbox(jroc,2)
    split_box(SE_lon,ieff,jeff) = split_box(NW_lon,ieff,jeffp1)
  enddo
  jroc = rocky(i,vnprocB)
  ieff = mapbox(jroc,1)
  jeff = mapbox(jroc,2)
  split_box(SE_lon,ieff,jeff) = 360*one_million
enddo

!*** Direct round-robin weight splitting

1307 continue

if (kwtmethod == 307) then
  jroc = 0
  number_of_obs_per_box(:,:) = 0
  box_weight(:,:) = 0
  do k=1,number_of_obs
    winc = obs(k, jp_key_wt)
    jroc = jroc + 1
    if (jroc > vnproc) jroc = 1
    i = mapbox(jroc,1)
    j = mapbox(jroc,2)
    dest_proc = (j-1)*vnprocA + i
    obs(k,jp_key_dest_proc) = dest_proc
    number_of_obs_per_box(i,j) = number_of_obs_per_box(i,j) + 1
    box_weight(i,j) = box_weight(i,j) + winc
  enddo
endif

!**   Re-map observations with modulo-VNPROC basis if requested


if (number_of_obs > 1 .and. LWTREMAP .and. .not.(COLLECT_NODE > 0)) then
  if (myproc == 1.and.LDprint_obs_distribution_info) write(log_io,*)'GLOBE_SPLIT_ODB: Re-mapping observations ...'

  allocate(obstmp(number_of_obs,3))

  do k=1,number_of_obs
    obstmp(k,1) = k
    obstmp(k,2) = obs(k,jp_key_dest_proc)
    obstmp(k,3) = obs(k,jp_key_seqno)
  enddo

  do k=1,number_of_obs
    dest_proc = obstmp(k,2)
    i = mod(dest_proc-1,vnprocA) + 1
    j = (dest_proc-1)/vnprocA + 1
    number_of_obs_per_box(i,j) = number_of_obs_per_box(i,j) - 1
  enddo

  key=3
  CALL keysort(error_code, obstmp, number_of_obs,key=key)

  do kk=1,vnproc
    next_proc(kk) = kk
  enddo

  do k=1,number_of_obs
    kk = obstmp(k,2)
    dest_proc = next_proc(kk)
    obstmp(k,2) = dest_proc
    next_proc(kk) = mod(next_proc(kk), vnproc) + 1
  enddo

  do kk=1,number_of_obs
    k = obstmp(kk,1)
    dest_proc = obstmp(kk,2)
    obs(k,jp_key_dest_proc) = dest_proc
  enddo

  do kk=1,number_of_obs
    dest_proc = obstmp(kk,2)
    i = mod(dest_proc-1,vnprocA) + 1
    j = (dest_proc-1)/vnprocA + 1
    number_of_obs_per_box(i,j) = number_of_obs_per_box(i,j) + 1
  enddo

  deallocate(obstmp)
endif


!**   Check for an error


nobs = sum(number_of_obs_per_box(:,:))
if (nobs /= number_of_obs) then
  write(log_io,*)'*** Error in GLOBE_SPLIT_ODB: Some obs. are missing'
  write(log_io,*)'# of obs. should be =',number_of_obs
  write(log_io,*)'    Splitting gives =',nobs
  call abor1(' Error in GLOBE_SPLIT_ODB: Some obs. are missing')
else
  if (myproc == 1.and.LDprint_obs_distribution_info) then
    write(log_io,*)'*** Obs. distribution info ***'
    total_number_of_obs_per_box(:,:) = total_number_of_obs_per_box(:,:) + number_of_obs_per_box(:,:)
    total_box_weight(:,:) = total_box_weight(:,:) + box_weight(:,:)
    ns = vnprocA * vnprocB
    summa(:) = 0
    sumsqr(:) = 0
    do j=1,vnprocB
      do i=1,vnprocA
         dest_proc = rocky(i,j)
         summa(1) = summa(1) + number_of_obs_per_box(i,j)
         sumsqr(1) = sumsqr(1) + dble(number_of_obs_per_box(i,j)) ** 2
         summa(2) = summa(2) + total_number_of_obs_per_box(i,j)
         sumsqr(2) = sumsqr(2) + dble(total_number_of_obs_per_box(i,j)) ** 2
         summa(3) = summa(3) + box_weight(i,j)
         sumsqr(3) = sumsqr(3) + dble(box_weight(i,j)) ** 2
         summa(4) = summa(4) + total_box_weight(i,j)
         sumsqr(4) = sumsqr(4) + dble(total_box_weight(i,j)) ** 2
         if (LDprint_obs_distribution_info) then
            write(log_io,1000) dest_proc, i, j, &
                 & number_of_obs_per_box(i,j),total_number_of_obs_per_box(i,j), &
                 & box_weight(i,j), total_box_weight(i,j)
1000        format(1x,i6,'# (i,j)=',2i6,', obs# =',2i12,', wt =',2f20.3)
         endif
      enddo
    enddo
    if (ns > 1) then
       do k=1,size(stdev)
          stdev(k) = sumsqr(k) - (summa(k) * (summa(k)/ns))
          stdev(k) = sqrt(stdev(k)/(ns-1))
       enddo
    else
       stdev(:) = 0_JPRD
    endif
    write(log_io,1001) '>sum  ',&
         & dble(nobs),dble(sum(total_number_of_obs_per_box)), &
         & sum(box_weight), sum(total_box_weight)
    write(log_io,1001) '>avg  ',&
         & dble(nobs)/dble(ns),dble(sum(total_number_of_obs_per_box))/dble(ns), &
         & sum(box_weight)/ns, sum(total_box_weight)/ns
    write(log_io,1001) '>stdev',stdev(:)
1001 format(1x,8x,a,12x,', obs# =',2f12.3,', wt =',2f20.3)
    
  endif
endif
IF (LHOOK) CALL DR_HOOK('GLOBE_SPLIT_ODB',1,ZHOOK_HANDLE)

END SUBROUTINE globe_split_odb
