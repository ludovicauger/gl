      subroutine simplify (ldflag)

!--- sets (ldflag=T) or unsets (ldflag=F) the simplified cost function
!--- for the truncated Newton algorithm

      USE YOMLUN
      USE PARDIMO
      USE YOEPHY
      USE YOPHLC
      USE YOMCOSJO
      USE YOMVAR
      USE YOMTNEWT , ONLY : LSIMPLE
      USE YOMCT0B , ONLY : LECMWF
      implicit logical (l)

      lsimple = (ldflag .and. .not. LAVCGL)

      if (ldflag .or. LAVCGL) then
        LEPHYS  = .false.
        LAGPHY  = .false.
        LSPHLC  = .true.
        LVARQCG = .false.
        LQSCATT = .true.
      else
        IF(LECMWF) THEN
          LEPHYS  = .true.
          LAGPHY  = .true.
          LSPHLC  = .false.
          LVARQCG = .true.
          LQSCATT = .false.
        ENDIF
      endif

      return
      end
