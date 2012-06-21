      SUBROUTINE wtfunc(
     $     klog_io, 
     $     CD_CWTLABEL, KWTMETHOD,
     $     KWTPARAM, KWT,
     $     PWTLIST, KWTLIST_LEN,
     $     PWTSCALING, 
     $     kerror_code)


      USE PARCONST , ONLY : TEN_THOUSAND,JP_BIGNUM,MAXWT
      USE YOMWT    , ONLY : CWTLABEL ,NWTMETHOD,NWTPARAM ,NWT,
     &            WTSCALING,WTLIST   ,NWTELEMS ,NWT1,NWT2,WT1,
     &            WT2,LWTREMAP
      USE YOMSIZEOF, ONLY : SIZEOF_INT,SIZEOF_REAL

      implicit none
      
      integer, intent(in)  :: klog_io
      character*(*), intent(in)  :: CD_CWTLABEL
      integer, intent(in)  :: KWTMETHOD, KWTPARAM, KWT
      integer, intent(in)  :: KWTLIST_LEN
      real,    intent(in)  :: PWTLIST(KWTLIST_LEN)
      real,    intent(in)  :: PWTSCALING
      integer, intent(out) :: kerror_code

! === END OF INTERFACE BLOCK ===


      INTERFACE 
#include "allocate_msg.h"
#include "memory_usage.h"
#include "print_wtfuncs.h"
      END INTERFACE 

      integer i, j, k
      integer log_io
      character*80 fmt

      log_io = klog_io
      kerror_code = 0

      CWTLABEL = CD_CWTLABEL
      NWTMETHOD = KWTMETHOD
      NWT = KWT
      NWTPARAM = KWTPARAM
      NWTELEMS = NWT * NWTPARAM
      WTSCALING = PWTSCALING

      if (KWTLIST_LEN < NWTELEMS) then
         write(log_io,*)'WTFUNC: Weight list is too small'
         write(log_io,*)
     $        '               Expected to be >= ',NWTELEMS
         write(log_io,*)
     $        '                        Actual = ',KWTLIST_LEN
         kerror_code = -1
         goto 9999
      endif

      WTLIST(1:min(MAXWT,NWTELEMS)) = PWTLIST(:)
      if (min(MAXWT,NWTELEMS) < MAXWT) then
         WTLIST(min(MAXWT,NWTELEMS)+1:) = 0
      endif

      if (ALLOCATED(WT1)) then
         call memory_usage(log_io,'WT1',
     $        -size(WT1),sizeof_int)
         DEALLOCATE(WT1)
         NWT1 = 0
      endif

      if (ALLOCATED(WT2)) then
         call memory_usage(log_io,'WT2',
     $        -size(WT2),sizeof_real)
         DEALLOCATE(WT2)
         NWT2 = 0
      endif

      select case (NWTMETHOD)
      case (0)
      case (100)
      case (107)
         NWT1 = 0
      case (1:5)
         NWT1 = 1
      case (101:105)
         NWT1 = 2
      case default
         write(log_io,*)
     $        'WTFUNC: Undefined  weighting method#',NWTMETHOD
         kerror_code = -1
         goto 9999
      end select

      NWT2 = max(0,NWTPARAM - NWT1)

      ALLOCATE(WT1(NWT1,NWT))

      call ALLOCATE_MSG(log_io,
     $     'WT1',sizeof_int,
     $     size(WT1), shape(WT1))

      ALLOCATE(WT2(NWT2,NWT))

      call ALLOCATE_MSG(log_io,
     $     'WT2',sizeof_real,
     $     size(WT2), shape(WT2))

      k = 0
      do j=1,NWT
         do i=1,NWT1
            k = k + 1
            WT1(i,j) = PWTLIST(k)
         enddo
         do i=1,NWT2
            k = k + 1
            WT2(i,j) = PWTLIST(k)
         enddo
      enddo

      write(log_io,*)'WTFUNC:    Weight function information'
      write(log_io,*)'                             Label : ',
     $     trim(CWTLABEL)
      write(log_io,*)'                     Method number : ',NWTMETHOD
      write(log_io,*)'                    Scaling factor : ',WTSCALING
      write(log_io,*)'        Total no. of weights (NWT) : ',NWT
      write(log_io,*)'  No. of integer parameters (NWT1) : ',NWT1
      write(log_io,*)'     No. of real parameters (NWT2) : ',NWT2
      write(log_io,*)'Total no. of parameters (NWTPARAM) : ',NWTPARAM
      write(log_io,*)'Round-robin re-mapping ? (LWTREMAP): ',LWTREMAP

      call PRINT_WTFUNCS(log_io, NWTMETHOD)

      write(log_io,*)'The range of weights will be between 0 and ',
     $     jp_bignum/ten_thousand - 1

      if (NWT1 > 0 .and. NWT2 > 0) then
         write(fmt,'("((1x,i4,1H/,",i3,"i5,5x,",i3,"f14.6))")') 
     $        NWT1, NWT2
         write(log_io,fmt=fmt) (j, WT1(:,j), WT2(:,j),j=1,NWT)
      else if (NWT1 > 0 .and. NWT2 <= 0) then
         write(fmt,'("((1x,i4,1H/,",i3,"i5))")') NWT1
         write(log_io,fmt=fmt) (j,WT1(:,j),j=1,NWT)
      else if (NWT2 > 0 .and. NWT1 <= 0) then
         write(fmt,'("((1x,i4,1H/,",i3,"f14.6))")') NWT2
         write(log_io,fmt=fmt) (j,WT2(:,j),j=1,NWT)
      endif

 9999 continue

      END SUBROUTINE wtfunc


