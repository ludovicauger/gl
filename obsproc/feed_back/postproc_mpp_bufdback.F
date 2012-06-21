#ifdef PARAL
      SUBROUTINE POSTPROC_MPP_BUFDBACK


      USE PARIOD   , ONLY : JPMXBF6H
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CSCATIO  ,CSSMIIO  ,
     &            CA1BUIO  ,CA2BUIO  ,CTEMPBF
      USE YOMIOD   , ONLY : NOUT
      USE YOMGLP   , ONLY : NOBF
      USE COMRUN   , ONLY : LCOLLECT
      USE YOMFDBAC , ONLY : LSINGFBF

#include "implic.h"

      INTERFACE
#include "wtfunc_obsort.h"
#include "lib_obsort.h"
#include "getinfo_obsort.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "bool_setparam_obsort.h"
      END INTERFACE

      integer info(8)
!     character*14 CL_bufrfile_in(JPMXBF6H),CL_bufrfile_out 
      character*14 CL_bufrfile_in(JPMXBF6H+1),CL_bufrfile_out 
      integer j, jslot, i_nfiles, i_max_loop
      
      WRITE(NOUT,'(''0*** POSTPROC_MPP_BUFDBACK'')')


!--   If there's need to collect BUFR-data into one BUFR-file
!     (i.e. LCOLLECT=.TRUE.), then we can do this via OBSORT library 
!     interface again

      if (LCOLLECT) then
!--   Processor#1 gets them all
        i_collect_node = 1

        if (LSINGFBF) then
          i_max_loop = 1
        else
          i_max_loop = NOBF
        endif

        do jslot=1,i_max_loop
!--   Input files: (BUFR-only)
          if (LSINGFBF) then
            CL_bufrfile_in(1) = CTEMPBF(jslot)
            i_nfiles = 1
          else
            CL_bufrfile_in(1) = CCONVIO(jslot)
            CL_bufrfile_in(2) = CTOVSIO(jslot)
            CL_bufrfile_in(3) = CSCATIO(jslot)
            CL_bufrfile_in(4) = CSSMIIO(jslot)
            CL_bufrfile_in(5) = CA1BUIO(jslot)
            CL_bufrfile_in(6) = CA2BUIO(jslot)
            i_nfiles = 6
          endif

          do j=1,i_nfiles
!--   Output file: 
            if (CL_bufrfile_in(j)(1:1) == '_') then
              CL_bufrfile_out = CL_bufrfile_in(j)(2:)
            else
              CL_bufrfile_out = CL_bufrfile_in(j)
              WRITE(NOUT,
     &         '(10x,''BUFR-file '',a,
     &         '' may get overwritten'')')
     &         trim(CL_bufrfile_out)
            endif


!--   Call the actual OBSORT library interface. 
!     Note: Unique sequence numbers are now generated internally
!           in the lib_obsort() and
!           that they have no special meaning at this stage anymore


            CALL setparam_obsort(NOUT,'SORT_DATA',
     &       .TRUE., iret)
            CALL setparam_obsort(NOUT,'DUPLICATE_CHECK',
     &       .FALSE.,iret)
            CALL setparam_obsort(NOUT,'CLUSTER_CHECK',
     &       .FALSE.,iret)
            CALL setparam_obsort(NOUT,'WRITE_IFS',
     &       .FALSE.,iret)
            CALL setparam_obsort(NOUT,'L_CMP_SEQNO_LIST',
     &       .FALSE., iret)

            CALL lib_obsort(
     &       'BUFRSORT',
     &       NOUT, i_collect_node,
     &       info, size(info),
     &       iret,
!--   Optional part:
     &       bufrfile_in=CL_bufrfile_in(j:j),
     &       bufrfile_out=CL_bufrfile_out)

          enddo               ! do j=1,i_nfiles

        enddo                  ! do jslot=1,NOBF

      endif

      END SUBROUTINE POSTPROC_MPP_BUFDBACK
#else
      subroutine dummy_postproc_mpp_bufdback
      USE PARIOD
      USE YOMCIOD
      USE YOMIOD
      USE YOMMPP
      USE YOMGLP
      USE COMRUN
      USE PARBUFR
      USE COMBUFR
      USE PARCMA
      USE YOMCMA
      USE PARSIM
      USE YOMSIM
      USE PARNUMC
      USE YOMNUMC
      USE YOMFDBAC
      end
#endif
