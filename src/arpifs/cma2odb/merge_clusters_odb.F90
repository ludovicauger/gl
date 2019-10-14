SUBROUTINE merge_clusters_odb(&
 & along_what,&
 & log_io, key, np, proc_pos,&
 & obs, break_even, &
 & nobs) 


<<<<<<< HEAD:src/odb/cma2odb/merge_clusters_odb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/merge_clusters_odb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARCONST , ONLY : TEN_THOUSAND
USE YOMSTDIN , ONLY : PRINT_NFIRST_OBS, CLUSTER_TOL
USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO

IMPLICIT NONE


CHARACTER (LEN = *), intent(in) :: along_what
INTEGER(KIND=JPIM), intent(in)       :: log_io, key, np, proc_pos
REAL(KIND=JPRD), intent(inout)       :: obs(:,0:)
INTEGER(KIND=JPIM), intent(inout)    :: break_even(np)
INTEGER(KIND=JPIM), intent(inout)    :: nobs(np)


! === END OF INTERFACE BLOCK ===

#include "print_obs_odb.intfb.h"

INTEGER(KIND=JPIM) :: tolerance
INTEGER(KIND=JPIM) :: i, k, k1, k2, refval, nobs_moved
INTEGER(KIND=JPIM) :: dest_proc

INTEGER(KIND=JPIM) :: dim1_obs, number_of_obs, to_print
INTEGER(KIND=JPIM) :: kk1
CHARACTER (LEN = 11) ::  title(size(obs, dim=2)-1)
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MERGE_CLUSTERS_ODB',0,ZHOOK_HANDLE)
title(:) = ' '
title(jp_key_lat)   = '   Latitude'
title(jp_key_lon)   = '  Longitude'
title(jp_key_seqno) = ' Sequence #'
if (proc_pos > 0) then
  title(proc_pos)   = 'Destination'
endif
dim1_obs = size(obs, dim=1)

tolerance = CLUSTER_TOL

#ifdef DEBUG
write(log_io,'(1x,a,i2,a,i4)')&
 & 'MERGE_CLUSTERS_ODB: Key=',key,&
 & '; along the '//along_what//'s; NPROCs=',np 
write(log_io,*)'  Cluster tolerance (CLUSTER_TOL) : ',tolerance
write(log_io,*)'  Length of the internal OBS-table =',size(obs,dim=1)
#endif

if (size(obs,dim=1) <= 1 .AND. LHOOK) CALL DR_HOOK('MERGE_CLUSTERS_ODB',1,ZHOOK_HANDLE)
if (size(obs,dim=1) <= 1) return  ! Too few obs.

#ifdef DEBUG
write(log_io,*)'  Input  break_even -pointers to the OBS-table:'
do i=1,np
  write(log_io,*) '  Box#',i,' : ',break_even(i),'. No. of obs: ',nobs(i)
enddo
#endif

OUTER_LOOP: do i=1,np-1
  k1 = break_even(i)
  k2 = break_even(i+1)

  if (k2 == k1) cycle OUTER_LOOP

#ifdef DEBUG
  number_of_obs = k2 - k1 + 1
  to_print      = max(1,min(5,number_of_obs))
  if (PRINT_NFIRST_OBS >= 0) then
    to_print   = min(PRINT_NFIRST_OBS,to_print)
  endif
  CALL print_obs_odb(&
   & log_io, to_print,&
   & 'MERGE_CLUSTERS_ODB(debug): Before move (a sample only)',&
   & obs(k1:k2,:), number_of_obs,&
   & title) 
#endif

  refval = obs(k1, key)
#ifdef DEBUG
  write(log_io,'(1x,a,i4,a,i12,a)')&
   & '  Reference position ('//along_what//') for box#',&
   & i,' is ',refval,' microdegrees' 
#endif

  LOOP: do k=k1+1,k2
    if (abs(int(obs(k, key)) - refval) >= tolerance) exit LOOP
    k1 = k
  enddo LOOP

  nobs_moved = max(0,min(k1 - break_even(i),nobs(i+1)))

  if (nobs_moved > 0) then

#ifdef DEBUG
    write(log_io,*)&
     & nobs_moved,' obs. moved from the box#',i+1,&
     & ' back to box#',i 
#endif

    if (proc_pos > 0) then
      dest_proc  = obs(break_even(i), proc_pos)
#ifdef DEBUG
      write(log_io,*) 'Destination processor id enforced to be ',dest_proc
#endif
      do k=break_even(i) + 1,k1
        obs(k, proc_pos) = dest_proc
      enddo
    endif

    kk1 = min(k1 + 1,break_even(i+1))
    number_of_obs = kk1 - break_even(i) + 1
    to_print      = number_of_obs
    if (PRINT_NFIRST_OBS >= 0) then
      to_print   = min(PRINT_NFIRST_OBS,to_print)
    endif
    CALL print_obs_odb(&
     & log_io, to_print,&
     & 'MERGE_CLUSTERS_ODB: After move (pivot + moved obs. + 1)',&
     & obs(break_even(i):kk1,:), number_of_obs,&
     & title) 

    break_even(i) = k1
    nobs(i)   = nobs(i)   + nobs_moved
    nobs(i+1) = nobs(i+1) - nobs_moved

  endif

enddo OUTER_LOOP

#ifdef DEBUG
!     write(log_io,*)'  ---------------------------------------------'
write(log_io,*)'  Output break_even -pointers to the OBS-table:'
do i=1,np
  write(log_io,*) '  Box#',i,' : ',break_even(i),'. No. of obs: ',nobs(i)
enddo
write(log_io,*)
IF (LHOOK) CALL DR_HOOK('MERGE_CLUSTERS_ODB',1,ZHOOK_HANDLE)
#endif

END SUBROUTINE merge_clusters_odb



