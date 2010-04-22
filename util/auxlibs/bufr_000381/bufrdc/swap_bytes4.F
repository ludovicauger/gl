C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      subroutine swap_bytes4(r1,r2)
c     ---------------------------------
      implicit none

      real*4 r1, r2
      real*4 r14
      real*4 r24
      integer*4 kint14,kint24

      equivalence(r14,kint14)
      equivalence(r24,kint24)



c Reverse order of bytes

      r14=r1

      call mvbits(kint14, 24, 8, kint24, 0)
      call mvbits(kint14, 16, 8, kint24, 8)
      call mvbits(kint14,  8, 8, kint24,16)
      call mvbits(kint14,  0, 8, kint24,24)
      r2=r24

      return
      end
