C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      logical function big_endian()

      implicit none

      integer*4            icharacter
      character*4 testcharacter
      integer*4             newint


      testcharacter="ABCD"

      newint=0
      read(testcharacter,'(a4)') icharacter
c     icharacter=transfer(testcharacter,0)

      call mvbits(icharacter, 0, 8, newint, 0)

      if(char(newint) .eq. 'A') then
c         little endian
          big_endian=.false.
      else
c         big endian
          big_endian=.true.
      end if
      end
