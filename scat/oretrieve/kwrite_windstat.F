      SUBROUTINE KWRITE_WINDSTAT(NWVC)

      USE      KSCAT_WIND
      IMPLICIT NONE

      INTEGER :: IWVC,NWVC

      WRITE(*,'(A20,36A5  )')'- Wind Inversion -',('-----',IWVC=1,NWVC)
      WRITE(*,'(A20,36I5  )')'Statistics/WVC: '  ,(IWVC,IWVC=1,NWVC)
      WRITE(*,'(A20,36I5  )')'# Empty Wind cells:',NWINDSTAT(1:NWVC,1)
      WRITE(*,'(A20,36I5  )')'# Valid Wind cells:',NWINDSTAT(1:NWVC,2)
      WRITE(*,'(A20,36F5.2)')'<# Ambiguities>:'   ,
     +        (NWINDSTAT(1:NWVC,3)+0.)/MAX(1,NWINDSTAT(1:NWVC,2))
      WRITE(*,'(A20,36A5  )')'------------------',('-----',IWVC=1,NWVC)

      END

