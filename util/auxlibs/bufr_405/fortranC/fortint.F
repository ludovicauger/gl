      program fortint
C Copyright 1981-2012 ECMWF.
C
C This software is licensed under the terms of the Apache Licence 
C Version 2.0 which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
C
C In applying this licence, ECMWF does not waive the privileges and immunities 
C granted to it by virtue of its status as an intergovernmental organisation 
C nor does it submit to any jurisdiction.
C
      character ret
      integer i(2)
      integer iret
      integer JBPW    
      integer ok
C
      ok=ichar('t')
C
      call check_int(i(1),i(2),ret)
      iret=ichar(ret)
      if (iret .eq. ok) then
       write(*,'(A)')'#define fortint int'
       write(*,'(A)')'#define INTEGER_MIN INT_MIN'
       call f_sizeof(i(1),i(2),JBPW)
       write(*,'(A,I2)')'#define JBPW_DEF ',JBPW*8
       goto 200
      endif
 
      call check_long(i(1),i(2),ret)
      iret=ichar(ret)
      if (iret .eq. ok) then
       write(*,'(A)')'#define fortint long'
       write(*,'(A)')'#define INTEGER_MIN LONG_MIN'
       call f_sizeof_retlong(i(1),i(2),JBPW)
       write(*,'(A,I2)')'#define JBPW_DEF ',JBPW*8
       goto 200
      endif
C
      call check_long_long(i(1),i(2),ret)
      iret=ichar(ret)
      if (iret .eq. ok) then
       write(*,'(A)')'#define fortint long long'
       write(*,'(A)')'#define INTEGER_MIN LONG_MIN'
       call f_sizeof_retlonglong(i(1),i(2),JBPW)
       write(*,'(A,I2)')'#define JBPW_DEF ',JBPW*8
       goto 200
      endif
 200   continue
      end

