C-----------------------------------------------------------------------
C     Created from the file 'f_src/blackbox_init.F'
C     on Mon Jan 13 12:02:55 GMT 1997 by Sami Saarinen@sorlons
C-----------------------------------------------------------------------
      SUBROUTINE blackbox_init(KOUT, CDATA_NAME, KDATA,
     $                         KMDI,
     $                         KANDATE, KANTIME,
     $                         KCOMPDATE, KCOMPTIME,
     $                         KFEEDBACK_SIZE, KRETCODE)
      integer, intent(in)       :: KOUT, KDATA, KMDI
      character*(*), intent(in) :: CDATA_NAME(KDATA)
      integer,  intent(out)     :: KANDATE, KANTIME
      integer,  intent(out)     :: KCOMPDATE, KCOMPTIME
      integer,  intent(out)     :: KFEEDBACK_SIZE, KRETCODE
      END SUBROUTINE blackbox_init
