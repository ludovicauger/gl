C-----------------------------------------------------------------------
C     Created from the file 'f_src/blackbox.F'
C     on Mon Jan 13 12:02:32 GMT 1997 by Sami Saarinen@sorlons
C-----------------------------------------------------------------------
      SUBROUTINE blackbox(
     $     KOUT, KATEGORY, KPRINT,
     $     KTEST_MDI,
     $     KCMBLI, ZCMCCC,
     $     KFEEDBACK, KFEEDBACK_SIZE,
     $     ZDATA, KDATA)
      integer, intent(in)  :: KOUT, KATEGORY, KPRINT, KTEST_MDI
      integer, intent(out) :: KCMBLI
      real,    intent(out) :: ZCMCCC
      integer, intent(in)  :: KFEEDBACK_SIZE, KDATA
      integer, intent(out) :: KFEEDBACK(0:KFEEDBACK_SIZE-1)
      real, intent(in)     :: ZDATA(KDATA)
      END SUBROUTINE blackbox
