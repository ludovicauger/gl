subroutine gmvchk(cc)

USE YOMGMV   , ONLY : GMV, GMVS, GMVT1, YT0
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLUN   , ONLY : NULOUT

implicit none

character*20 cc

integer jkglo,ibl,icend
real*8 zgmv, zgmvs, zgmvmt, zgmvmtm, zgmvmtl

zgmv    = 0.d0
zgmvs   = 0.d0
zgmvmt  = 0.d0
zgmvmtm = 0.d0
zgmvmtl = 0.d0

DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
  IBL=(JKGLO-1)/YRDIM%NPROMA+1
  ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
  zgmv=zgmv+SUM(GMV(1:ICEND,1:YRDIMV%NFLEVG,YT0%MTL,IBL))
  zgmvs    = zgmvs   + SUM(GMVS(1:ICEND,YT0%MSP,IBL))
  zgmvmt   = zgmvmt  + SUM(GMV(1:ICEND,1:YRDIMV%NFLEVG,YT0%MT,IBL))
  zgmvmtm  = zgmvmtm + SUM(GMV(1:ICEND,1:YRDIMV%NFLEVG,YT0%MTM,IBL))
  zgmvmtl  = zgmvmtl + SUM(GMV(1:ICEND,1:YRDIMV%NFLEVG,YT0%MTl,IBL))
! write(0,*) "JJJ GMVCHK ",cc,": IBL,GMVS:,IBL,GMV,GMVS,GMVMT,GMVMTM,GMVMTL,=", IBL, &
!     & SUM(GMV(1:ICEND,1:NFLEVG,YT0%MTL,IBL)), &
!     & SUM(GMVS(1:ICEND,YT0%MSP,IBL)),         &
!     & SUM(GMV(1:ICEND,1:NFLEVG,YT0%MT,IBL)),  &
!     & SUM(GMV(1:ICEND,1:NFLEVG,YT0%MTM,IBL)), &
!     & SUM(GMV(1:ICEND,1:NFLEVG,YT0%MTL,IBL))
ENDDO

write(0,*) "JJJ GMVCHK ",cc,": sum GMV,GMVS,GMVMT,GMVMTM,GMVMTL,=", zgmv, zgmvs, zgmvmt, zgmvmtm, zgmvmtl
write(NULOUT,*) "JJJ GMVCHK ",cc,": sum GMV,GMVS,GMVMT,GMVMTM,GMVMTL,=", zgmv, zgmvs, zgmvmt, zgmvmtm, zgmvmtl
                                        
end

