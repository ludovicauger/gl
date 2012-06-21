#if defined(INT_VERSION)
#define GENERIC_TYPE     INTEGER
#define GENERIC_DTYPE    1
#define GENERIC_SUBNAME  int_keysort
#define GENERIC_HEAPSORT int_heap_sort
#endif

#if defined(REAL_VERSION)
#define GENERIC_TYPE     REAL
#define GENERIC_DTYPE    2
#define GENERIC_SUBNAME  real_keysort
#define GENERIC_HEAPSORT real_heap_sort
#endif

#ifndef C90
#if defined(CRAY) && !defined(T3D)
#define C90
#endif
#endif

      SUBROUTINE GENERIC_SUBNAME(log_io, key, v, dim1_v, len_v,
     $     index_vector)

      implicit none
      integer, intent(in)              :: log_io, key
      integer, intent(in)              :: dim1_v, len_v
      GENERIC_TYPE, intent(inout)      :: v(:, :)
      integer, intent(inout), OPTIONAL :: index_vector(:)
! === END OF INTERFACE BLOCK ===

#ifdef C90
      integer index_v(len_v)
      GENERIC_TYPE data_v(len_v)
      integer mode, radix
      parameter (radix = 1)     ! Radix-1 sort
      integer work_array(256)   ! 256 because of Radix-1 sort
#endif

      integer t1, t2, iusrcl
      external iusrcl
      double precision timediff
      timediff(t1,t2) = dble(t2-t1)/1000.0D0

      if (key < 1 .or. key > dim1_v) then
         write(log_io,*)
     $        '*** Error in KEYSORT: KEY must be within 1 and ',
     $        dim1_v  
         call endrun
      endif

      if (present(index_vector)) then
         write(log_io,*)
     $        '*** Error in KEYSORT: Sorting via index-vector '//
     $        'not implemented yet'
         call endrun
      endif

      if (len_v <= 1) return

      t1 = iusrcl()
      
#ifdef C90
      mode  = GENERIC_DTYPE     
      data_v(:) = v(key, :)
      CALL orders(mode, work_array, data_v, index_v, len_v,
     $     1,                   ! ireclth
     $     8,                   ! ikeylth
     $     radix)
      v(:,:) = v(:,index_v(:))
#else /* not C90 */
      if (dim1_v > 0 .and. len_v > 0) then
         CALL GENERIC_HEAPSORT(log_io, key, v(1,1), dim1_v, len_v)
      endif
#endif

      t2 = iusrcl()
      write(log_io,9000) key,dim1_v,len_v,timediff(t1,t2)
 9000 format(1x,'KEYSORT: SORT-time for KEY=',i4,
     $     '. Table size=',i2,' x',i8,
     $     1x,f10.4,' sec.')

      END SUBROUTINE GENERIC_SUBNAME




#ifndef C90
      SUBROUTINE GENERIC_HEAPSORT(log_io, key, v, dim1_v, len_v)
      implicit none
      integer, intent(in) :: log_io, key, dim1_v, len_v
      GENERIC_TYPE, intent(inout) :: v(dim1_v, len_v)
! === END OF INTERFACE BLOCK ===
      INTEGER i,j,right,left
      GENERIC_TYPE t(dim1_v)      ! Temporary array

      if (len_v < 2) return
      left  = len_v/2+1
      right = len_v

      LOOP: do 

         if(left > 1)then
            left = left-1
            t(1:dim1_v) = v(1:dim1_v,left)
         else
            t(1:dim1_v) = v(1:dim1_v,right)
            v(1:dim1_v,right) = v(1:dim1_v,1)
            right    = right-1

            if (right == 1)then
               v(1:dim1_v,1) = t(1:dim1_v)
               exit LOOP
            endif

         endif

         i = left
         j = left+left
         
         do while (j <= right)
            if (j < right)then
               if (v(key,j) < v(key,j+1)) j = j+1
            endif
            if (t(key) < v(key,j))then
               v(1:dim1_v,i) = v(1:dim1_v,j)
               i    = j
               j    = j+j
            else
               j    = right+1
            endif
         enddo

         v(1:dim1_v,i) = t(1:dim1_v)

      enddo LOOP

      END SUBROUTINE GENERIC_HEAPSORT
#endif

