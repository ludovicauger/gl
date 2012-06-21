      SUBROUTINE globe_split(log_io,
     I     min_obstype_used, max_obstype_used,
     B     obs, dim1_obs, number_of_obs,
     O     split_box, number_of_obs_per_box, 
     O     box_weight)

      USE parconst, ONLY : TEN_THOUSAND, ONE_MILLION,
     &                     NW_LAT, NW_LON, SE_LAT, SE_LON
      USE YOMPARALLEL, ONLY : NPROCA   ,NPROCB, NPROC
      USE yomkeys, ONLY : JP_KEY_WT,  JP_KEY_PROC,
     &                    JP_KEY_LON, JP_KEY_LAT
      USE yomparallel, ONLY : COLLECT_NODE
      USE yomstdin, ONLY    : CLUSTER_CHECK

      implicit none
c
c... New version on 21-Mar-1996
c


      integer, intent(in)    :: log_io
      integer, intent(in)    :: min_obstype_used, max_obstype_used
      integer, intent(in)    :: dim1_obs, number_of_obs
      integer, intent(inout) :: obs(dim1_obs, number_of_obs)
      integer, intent(out)   :: split_box(4, nprocA, nprocB)
      integer, intent(out)   :: number_of_obs_per_box(nprocA, nprocB)
      real,    intent(out)   :: box_weight(nprocA, nprocB)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "endrun.h"
#include "merge_clusters.h"
      END INTERFACE

      INTERFACE KEYSORT
#include "int_keysort.h"
      END INTERFACE

      integer i, j, k
      integer owner_proc, dest_proc, key, k_obs, nobs
      real winc, wsum
      real wstripA, wstripB
      real wtotalA, wtotalB(nprocA)
      integer nobsA, nobsB(nprocA), nobsB_per_lon_box(nprocB)
      integer break_even(nproc)

c
c**   A schematic concept of the"split_box":
c
c     1) Determines the N/W & S/E (LAT,LON)-corners of the sorting boxes.
c     2) One box per (destination) processor.
c     3) Global origin (i.e. N/W corner of processor (1,1)) at 
c        North Pole & Greenwich. Coincides with //-IFS definition.
c     4) LAT and LON values temporarely reset to start from
c        (0,0) to span over the range of [0..180] x [0..360],
c        respectively.
c
c (NW_lat, NW_lon)
c     x - - - - - - - - - - - - - - - - - - - - - - - - x 
c     |                                                 |
c     |                                                 |
c     |                                                 |
c     |                                                 |
c     |                                                 |
c     |                A split box                      |
c     |                                                 |
c     |                                                 |
c     |                                                 |
c     |                                                 |
c     |                                                 |
c     x - - - - - - - - - - - - - - - - - - - - - - - - x 
c                                                (SE_lat, SE_lon)
c

      write(log_io,'(1x,a,2i5)')
     $'GLOBE_SPLIT: Geographical sorting: nprocA & nprocB = ',
     $ nprocA, nprocB

      if (min_obstype_used == max_obstype_used) then
      write(log_io,'(1x,a,i3)')
     $'             Observation type in concern = ',min_obstype_used
      else
      write(log_io,'(1x,a,i3,a,i3)')
     $'             Observation type range from ',
     $min_obstype_used,' to ',max_obstype_used
      endif

c
c**   Setup some total quantities first
c

      split_box(:,:,:) = 0
      number_of_obs_per_box(:,:) = 0
      box_weight(:,:)  = 0

      nobsA = number_of_obs
      wtotalA = 0
      do k=1,nobsA
         winc = obs(jp_key_wt,k)/ten_thousand
         wtotalA = wtotalA + winc
      enddo

      write(log_io,'(1x,a,f15.2)')
     $     '             Total weight (wtotalA) = ',wtotalA

c
c**   If some node is going to get all data anyway, why bother
c     to go through all that burden below!
c

      if (COLLECT_NODE > 0) then
         dest_proc = COLLECT_NODE
         i = mod(dest_proc-1,nprocA) + 1
         j = (dest_proc-1)/nprocA + 1
         split_box(NW_lat,i,j) = 0
         split_box(NW_lon,i,j) = 0
         split_box(SE_lat,i,j) = 180*one_million
         split_box(SE_lon,i,j) = 360*one_million
         number_of_obs_per_box(i,j) = number_of_obs
         box_weight(i,j) = wtotalA

c***  Before <---  weight     x 10 000 + owner_proc 
c***  After   ---> owner_proc x 10 000 + dest_proc
         do k=1,number_of_obs
            owner_proc = mod(obs(jp_key_proc,k),ten_thousand)
            obs(jp_key_proc,k) = owner_proc * ten_thousand + dest_proc
         enddo

         return
      endif

c
c***  Split with respect to the LAT-direction (nprocA)
c

      if (nprocA > 1) then
         key=jp_key_lat
         CALL keysort(log_io, key, obs, dim1_obs, nobsA)
      endif

      i = 1
      split_box(NW_lat, i, 1) = 0
      wstripA = wtotalA/nprocA

      nobsB(:)   = 0
      wtotalB(:) = 0

      break_even(:) = 0
      wsum = 0
      do k=1,nobsA
         winc = obs(jp_key_wt,k)/ten_thousand
         wsum = wsum + winc
         
         if (wsum > i * wstripA .and. i < nprocA) then
            break_even(i) = k - 1
            i = i + 1
            split_box(NW_lat, i, 1) = obs(jp_key_lat, k)
         endif

         nobsB(i)   = nobsB(i) + 1
         wtotalB(i) = wtotalB(i) + winc
      enddo
      break_even(nprocA) = nobsA

c
c**   Merge observations to belong to the same latitude band
c     where the observation at the break_even -position belongs.
c     Since the match is almost exact, we don't change the actual
c     split_box dimensions.
c     Furthermore, weights are not adjusted.
c

      if ( CLUSTER_CHECK .and. nprocA > 1 .and. 
     $     nobsA > 0 ) then
         key = jp_key_lat
         CALL merge_clusters(
     $        'latitude',
     $        log_io, key, nprocA, -1,
     $        obs, break_even, 
     $        nobsB)
      endif



      do i=1,nprocA-1
         split_box(SE_lat,i,1) = split_box(NW_lat,i+1,1)
      enddo
      split_box(SE_lat,nprocA,1) = 180*one_million

      do j=2,nprocB
         do i=1,nprocA
            split_box(NW_lat,i,j) = split_box(NW_lat,i,1)
            split_box(SE_lat,i,j) = split_box(SE_lat,i,1)
         enddo
      enddo

c
c**   Continue with the LON-direction (nprocB); one LAT-strip at a time
c

      number_of_obs_per_box(:,:) = 0

      k_obs = 0
      do i=1,nprocA
         if (nprocB > 1) then
            key=jp_key_lon
            CALL keysort(log_io, key, 
     $                   obs(:, k_obs+1:), dim1_obs, nobsB(i))
         endif

         wstripB = wtotalB(i)/nprocB

         split_box(NW_lon,i,1) = 0

         write(log_io,'(1x,a,1x,i4,1x,f15.2,1x,i12,1x,f15.2)')
     $        '>>> i, wtotalB(i), nobsB(i), wstripB =',
     $             i, wtotalB(i), nobsB(i), wstripB

         nobsB_per_lon_box(:) = 0
         break_even(:) = 0
         wsum = 0
         j = 1
         dest_proc  = (j-1)*nprocA + i

         do k=k_obs+1,k_obs+nobsB(i)
            winc = obs(jp_key_wt,k)/ten_thousand
            wsum = wsum + winc

            if (wsum > j * wstripB .and. j < nprocB) then
               break_even(j) = k - 1
               j = j + 1
               split_box(NW_lon, i, j) = obs(jp_key_lon, k)
               dest_proc  = (j-1)*nprocA + i
            endif

            owner_proc = mod(obs(jp_key_proc,k),ten_thousand)
c***  Before <---  weight     x 10 000 + owner_proc 
c***  After   ---> owner_proc x 10 000 + dest_proc
            obs(jp_key_proc,k) = owner_proc * ten_thousand + dest_proc

            nobsB_per_lon_box(j)       = nobsB_per_lon_box(j) + 1
c--         number_of_obs_per_box(i,j) = number_of_obs_per_box(i,j) + 1
            box_weight(i,j)            = box_weight(i,j) + winc
         enddo
         break_even(nprocB) = k_obs+nobsB(i)

c
c**   Merge observations to belong to the same longitude box
c     where the observation at the break_even -position belongs.
c     Since the match is almost exact, we don't change the actual
c     split_box dimensions.
c     Furthermore, weights are not adjusted.
c

         if ( CLUSTER_CHECK .and. nprocB > 1 .and.
     $        nobsB(i) > 0 ) then
            key = jp_key_lon
            CALL merge_clusters(
     $           'longitude',
     $           log_io, key, nprocB, jp_key_proc,
     $           obs, break_even,
     $           nobsB_per_lon_box)
         endif



         do j=1,nprocB
            number_of_obs_per_box(i,j) = nobsB_per_lon_box(j)
         enddo

         k_obs = k_obs + nobsB(i)
      enddo

      do i=1,nprocA
         do j=1,nprocB-1
            split_box(SE_lon,i,j) = split_box(NW_lon,i,j+1)
         enddo
         split_box(SE_lon, i, nprocB) = 360*one_million
      enddo

c
c**   Check for an error
c

      nobs = sum(number_of_obs_per_box(:,:))
      if (nobs /= number_of_obs) then
         write(log_io,*)
     $        '*** Error in GLOBE_SPLIT: Some obs. are missing'
         write(log_io,*)'# of obs. should be =',number_of_obs
         write(log_io,*)'    Splitting gives =',nobs
         call endrun
      endif

      END SUBROUTINE globe_split


