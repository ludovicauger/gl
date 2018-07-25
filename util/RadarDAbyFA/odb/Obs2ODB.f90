      subroutine Obs2ODB

      use mod_kons, only : jpim
      use mod_nml, only : lupsclFA, npools
      use mod_obs, only : odb_dbname_ccma, odb_dbname_ecma,odb_handle_ccma, odb_handle_ecma 

      use odb_module

      implicit none

      integer(kind=jpim) :: odb_npools, rc

! ! ODB database must be open to all tasks

      odb_dbname_ecma = 'ECMA'
      odb_npools=npools
      odb_handle_ecma = ODB_open(odb_dbname_ecma,'NEW',npools=odb_npools)

      if ( odb_npools /= npools ) then 
      print*, 'odb_npools /= npools (ECMA) ? odb_npools=',odb_npools,' npools=',npools
      call abort
      endif

      CALL CalculateDobsTables('R')

      CALL DistributeRadarObs

      CALL DoODBECMA

      rc = ODB_close(odb_handle_ecma,save=.TRUE.)

!
      if ( lupsclFA ) then

      odb_dbname_ccma = 'CCMA'
      odb_npools=npools
      odb_handle_ccma = ODB_open(odb_dbname_ccma,'NEW',npools=odb_npools)

      if ( odb_npools /= npools ) then
      print*, 'odb_npools /= npools (CCMA) ? odb_npools=',odb_npools,' npools=',npools
      call abort
      endif

      CALL CalculateDobsTables('A')

      CALL DistributePseudoAMDRObs

      CALL DoODBCCMA

      rc = ODB_close(odb_handle_ccma,save=.TRUE.)

      endif

      END subroutine Obs2ODB
