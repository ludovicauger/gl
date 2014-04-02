subroutine gflchk(cc)

USE YOMLUN   , ONLY : NULOUT
USE YOMGFL   , ONLY : GFL, GFLT1
USE YOM_YGFL , ONLY : YGFL, YGFLC
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMDIMV  , ONLY : YRDIMV

implicit none

character*20 cc

real*8 zgfl, zgfl1
integer jgfl, jkglo
logical lgp, lt1
integer j1, j2
integer ibl,icend


    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LGP.AND.YGFLC(JGFL)%LT1) THEN
        ZGFL=0.d0
        ZGFL1=0.d0
        DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
          IBL=(JKGLO-1)/YRDIM%NPROMA+1
          ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
          DO J1=1,YRDIMV%NFLEVG
            DO J2=1,ICEND
               ZGFL  = ZGFL  + GFL  (J2,J1,YGFLC(JGFL)%MP,IBL)
               ZGFL1 = ZGFL1 + GFLT1(J2,J1,YGFLC(JGFL)%MP,IBL)
            ENDDO
          ENDDO
        ENDDO
        ! write(0,*)      "JJJ GFLCHK ",cc," JGFL,ZGFL,ZGFL1=",JGFL,ZGFL,ZGFL1
        ! write(NULOUT,*) "JJJ GFLCHK ",cc," JGFL,ZGFL,ZGFL1=",JGFL,ZGFL,ZGFL1
      ENDIF
    ENDDO

end
