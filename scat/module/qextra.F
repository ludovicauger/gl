
      MODULE QEXTRA

!       Extra paramters needed for qretrieve

!       PARAMETERS :
!       jpBytpW
        INTEGER, PARAMETER :: jpBytpW=4

!       OTHERS :
c       lDebug:     To provide debugging output
c       lRanWrt:    Random write out of processed data
c       rMDI:       Real missing data indicator (as in BUFR)
c       nMDI:       Integer missing data indicator (as in BUFR)
c       rBig:       Real large number
c       rEps:       Real small number

        LOGICAL :: lDebug, lRanWrt
        INTEGER :: nMDI
        REAL :: rMDI, rBig, rEps

      END MODULE QEXTRA
