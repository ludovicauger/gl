#!/usr/bin/env python

"""
this tools serves 2 purposes.

First it converts an AuxClm file from EE format to some ascii format.
This ascii format was specifically requested by ESA to allow manual
editing of the file contents (see AI L1B PM17.5). In the L1B team a
special Aux-file-editor has been or will be constructed that should be
able to handle the generated ascii format.
Second, it serves as an example how you could handle (read/write) EE
formatted files in python.
"""

#  #[ imported modules
import os,sys,struct,pprint
#  #]

class EE_Headers:
    #  #[
    """
    A class for handling the the headers as used by the ADM-Aeolus L2bP
    software.
    This code serves as demonstration on how you could use Earth Explorer
    files inpython.

    Written by: J. de Kloe, KNMI, 2009.
    
    """
    def __init__(self,fd):
        #  #[
        self.fd           = None
        self.RawData      = None
        self.LastUsedByte = -1
        #  #]
    def UnpackBytes(self,f):
        #  #[
        s = struct.calcsize(f)
        b1 = self.LastUsedByte+1
        b2 = b1 + s
        self.LastUsedByte = self.LastUsedByte+s
        #print "b1 = ",b1," b2 = ",b2
        #print "raw bytes = ",";".join(str(ord(c)) for c in self.RawData[b1:b2])

        return struct.unpack(f,self.RawData[b1:b2])
        #  #]
    def Get_MPH_Format(self):
        #  #[
        MPH_format = "1247c" # just read as a blob of bytes for now
        return MPH_format
        #  #]
    def Read_MPH(self):
        #  #[
        f = self.Get_MPH_Format()
        s = struct.calcsize(f)
        b1 = self.LastUsedByte+1
        b2 = b1 + s
        bytes = struct.unpack(f,self.RawData[b1:b2])
        self.LastUsedByte = self.LastUsedByte+s
        return bytes
        #  #]
    def Get_AuxClim_SPH_Format(self):
        #  #[
        AuxClim_SPH_format = "486c"  # just read as a blob of bytes for now
        return AuxClim_SPH_format
        #  #]
    def Read_AuxClim_SPH(self):
        #  #[
        f = self.Get_AuxClim_SPH_Format()
        s = struct.calcsize(f)
        b1 = self.LastUsedByte+1
        b2 = b1 + s
        bytes = struct.unpack(f,self.RawData[b1:b2])
        self.LastUsedByte = self.LastUsedByte+s        
        return bytes
        #  #]
    #  #]
class AuxClim(EE_Headers):
    #  #[
    """
    A class for handling the AuxClim fileformat as used by the ADM-Aeolus L2bP
    software.
    This code serves as demonstration on how you could use Earth Explorer
    files inpython.

    Written by: J. de Kloe, KNMI, 2009.
    
    """
    #  #[ class constants
    Big_Endian = ">"
    #  #]
    def __init__(self):
        #  #[
        self.fd           = None
        self.RawData      = None
        self.LastUsedByte = -1
        #  #]
    def ReadFile(self,InputFile,
                 NumClimLatLonAltBlocks,NumClimLonAltBlocks,
                 NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        print "Reading input file: \n"+InputFile
        InputFile_DBL = InputFile+".DBL"
        InputFile_HDR = InputFile+".HDR"

        self.RawData = open(InputFile_DBL).read()
        self.LastUsedByte = -1

        result = self.Read_AuxClim_Data(NumClimLatLonAltBlocks,
                                        NumClimLonAltBlocks,
                                        NumClimAltBlocks,
                                        NumClimDataBlocks)
        return result
        #  #]
    #------------------------------
    # subroutines for internal use:
    #------------------------------
    def Get_ClimData_format(self):
        #  #[
        # Fortran definition:
        # ! see L2B/2C IODD, sec 5.3.3, table 99
        # TYPE ClimData_type
        #    integer(IntAl)     :: StartAltitude ! m
        #    integer(IntAl)     :: EndAltitude   ! m
        #    integer(IntAl)     :: S             ! 10^-3 Sr
        #    integer(IntAl)     :: S_stdev       ! 10^-3 Sr
        # END TYPE ClimData_type
        
        ClimData_format = "4l"
        return ClimData_format
        #  #]
    def Read_ClimData(self):
        #  #[
        f= self.Big_Endian + "4l"
        (StartAltitude,EndAltitude,S,S_stdev) = self.UnpackBytes(f)
        return (StartAltitude,EndAltitude,S,S_stdev)
        #  #]
    def Get_ClimAlt_Format(self,NumClimDataBlocks):
        #  #[
        # Fortran definition:
        # ! see L2B/2C IODD, sec 5.3.3, table 98
        # TYPE ClimAlt_type
        #    integer(IntAl)     :: StartLongitude ! 10^-6 deg E
        #    integer(IntAl)     :: EndLongitude   ! 10^-6 deg E
        #    integer(IntAs)     :: Num_Altitude_Ranges
        #    TYPE(ClimData_type), dimension(:), pointer :: ClimData
        # END TYPE ClimAlt_type

        ClimData_format = self.Get_ClimData_format()
        ClimAlt_format = "2lh"+NumClimDataBlocks*ClimData_format
        return ClimAlt_format
        #  #]
    def Read_ClimAlt(self,NumClimDataBlocks):
        #  #[
        f= self.Big_Endian + "2lh"
        (StartLongitude,EndLongitude,Num_Altitude_Ranges) = self.UnpackBytes(f)

        if (NumClimDataBlocks != Num_Altitude_Ranges):
            print "ERROR in Read_ClimAlt..."
            print "self.LastUsedByte = ",self.LastUsedByte
            print "NumClimDataBlocks   = ",NumClimDataBlocks
            print "Num_Altitude_Ranges = ",Num_Altitude_Ranges
            print "Expected these numbers to be equal"
            os._exit(1)

        ClimData_array = []
        for i in range(Num_Altitude_Ranges):
            data = self.Read_ClimData()
            ClimData_array.append(data)
            
        return (StartLongitude,EndLongitude,Num_Altitude_Ranges,ClimData_array)
        #  #]
    def Get_ClimLonAlt_Format(self,NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        # Fortran definition:
        # ! see L2B/2C IODD, sec 5.3.3, table 97
        # TYPE ClimLonAlt_type
        #    integer(IntAl)     :: StartLatitude ! 10^-6 deg N
        #    integer(IntAl)     :: EndLatitude   ! 10^-6 deg N
        #    integer(IntAs)     :: Num_Longitude_Ranges
        #    TYPE(ClimAlt_type), dimension(:), pointer :: ClimAlt
        # END TYPE ClimLonAlt_type

        ClimAlt_format = self.Get_ClimAlt_Format(NumClimDataBlocks)
        ClimLonAlt_format = "2lh"+NumClimAltBlocks*ClimAlt_format
        return ClimLonAlt_format
        #  #]
    def Read_ClimLonAlt(self,NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        f= self.Big_Endian + "2lh"
        (StartLatitude,EndLatitude,Num_Longitude_Ranges) = self.UnpackBytes(f)

        if (NumClimAltBlocks != Num_Longitude_Ranges):
            print "ERROR in Read_ClimLonAlt..."
            print "self.LastUsedByte = ",self.LastUsedByte
            print "NumClimAltBlocks     = ",NumClimAltBlocks
            print "Num_Longitude_Ranges = ",Num_Longitude_Ranges
            print "Expected these numbers to be equal"
            os._exit(1)

        ClimAlt_array = []
        for i in range(Num_Longitude_Ranges):
            data = self.Read_ClimAlt(NumClimDataBlocks)
            ClimAlt_array.append(data)
            
        return (StartLatitude,EndLatitude,Num_Longitude_Ranges,ClimAlt_array)
        #  #]
    def Get_ClimLatLonAlt_format(self,NumClimLonAltBlocks,
                                 NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        # Fortran definition:
        # ! see L2B/2C IODD, sec 5.3.3, table 96
        # TYPE ClimLatLonAlt_type
        #    TYPE(DateTimeType) :: StartDateTime ! UTC
        #    TYPE(DateTimeType) :: EndDateTime   ! UTC
        #    integer(IntAs)     :: Num_Latitude_Ranges
        #    TYPE(ClimLonAlt_type), dimension(:), pointer :: ClimLonAlt
        # END TYPE ClimLatLonAlt_type

        ClimLonAlt_Format = self.Get_ClimLonAlt_Format(NumClimAltBlocks,
                                                       NumClimDataBlocks)
        ClimLatLonAlt_format = "6lh"+NumClimLonAltBlocks*ClimLonAlt_Format
        return ClimLatLonAlt_format
        #  #]
    def Read_ClimLatLonAlt(self,NumClimLonAltBlocks,NumClimAltBlocks,
                           NumClimDataBlocks):
        #  #[
        f = self.Big_Endian + "3l"
        StartDateTime = self.UnpackBytes(f)
        EndDateTime   = self.UnpackBytes(f)
        
        f = self.Big_Endian + "h"
        Num_Latitude_Ranges = self.UnpackBytes(f)[0]

        if (NumClimLonAltBlocks != Num_Latitude_Ranges):
            print "ERROR in Read_ClimLatLonAlt..."
            print "self.LastUsedByte = ",self.LastUsedByte
            print "NumClimLonAltBlocks = ",NumClimLonAltBlocks
            print "Num_Latitude_Ranges = ",Num_Latitude_Ranges
            print "Expected these numbers to be equal"
            os._exit(1)
            
        ClimLonAlt_Array = []
        for i in range(Num_Latitude_Ranges):
            #print "Read_ClimLatLonAlt: i=",i
            data = self.Read_ClimLonAlt(NumClimAltBlocks,
                                        NumClimDataBlocks)
            ClimLonAlt_Array.append(data)
        
        return (StartDateTime,EndDateTime,Num_Latitude_Ranges,ClimLonAlt_Array)
        #  #]
    def Get_AuxClim_DS_format(self,NumClimLatLonAltBlocks,NumClimLonAltBlocks,
                              NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        # Fortran definition:
        # ! see L2B/2C IODD, sec 5.3.3, table 95
        # TYPE AuxClim_DS_type
        #    integer(IntAs) :: Num_DateTime_Ranges
        #    TYPE(ClimLatLonAlt_type), dimension(:), pointer :: ClimLatLonAlt
        # END TYPE AuxClim_DS_type

        ClimLatLonAlt_format = self.Get_ClimLatLonAlt_format(NumClimLonAltBlocks,
                                                             NumClimAltBlocks,
                                                             NumClimDataBlocks)
        AuxClim_DS_format = "h"+NumClimLatLonAltBlocks*ClimLatLonAlt_format
        return AuxClim_DS_format
        #  #]
    def Read_AuxClim_DS(self,NumClimLatLonAltBlocks,NumClimLonAltBlocks,
                        NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        f = self.Big_Endian + "h"
        Num_DateTime_Ranges = self.UnpackBytes(f)[0]
        #print "Num_DateTime_Ranges = ",Num_DateTime_Ranges

        if (NumClimLatLonAltBlocks != Num_DateTime_Ranges):
            print "ERROR in Read_AuxClim_DS..."
            print "self.LastUsedByte = ",self.LastUsedByte
            print "NumClimLatLonAltBlocks = ",NumClimLatLonAltBlocks
            print "Num_DateTime_Ranges    = ",Num_DateTime_Ranges
            print "Expected these numbers to be equal"
            os._exit(1)
            
        ClimLatLonAlt_format = self.Big_Endian + \
                               self.Get_ClimLatLonAlt_format(NumClimLonAltBlocks,
                                                             NumClimAltBlocks,
                                                             NumClimDataBlocks)
        ClimLatLonAlt_Array = []
        for i in range(Num_DateTime_Ranges):
            #print "Read_AuxClim_DS: i=",i," [DateTime_Range counter]"
            data = self.Read_ClimLatLonAlt(NumClimLonAltBlocks,
                                           NumClimAltBlocks,
                                           NumClimDataBlocks)
            ClimLatLonAlt_Array.append(data)

        return (Num_DateTime_Ranges,ClimLatLonAlt_Array)
        #  #]    
    def Get_AuxClim_Data_format(self,NumClimLatLonAltBlocks,NumClimLonAltBlocks,
                                NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        # Fortran definition:
        # TYPE AuxClim_DataType
        #    ! default headers needed for all EE_CFI type files
        #    TYPE(FH_type),          pointer :: FH
        #    TYPE(MPH_type),         pointer :: MPH
        #    TYPE(AuxClim_SPH_type), pointer :: SPH
        #    !
        #    ! the attached datasets
        #    TYPE(AuxClim_DS_type), pointer :: AuxClim_DS
        # END TYPE AuxClim_DataType
        
        
        AuxClim_DS_format = self.Get_AuxClim_DS_format(NumClimLatLonAltBlocks,
                                                       NumClimLonAltBlocks,
                                                       NumClimAltBlocks,
                                                       NumClimDataBlocks)
        MPH_format         = self.Get_MPH_Format()
        AuxClim_SPH_format = self.Get_AuxClim_SPH_Format()
        Big_Endian = ">"

        AuxClim_Data_format = Big_Endian+MPH_format+AuxClim_SPH_format+\
                              AuxClim_DS_format
        return AuxClim_Data_format
        #  #]

    def Read_AuxClim_Data(self,NumClimLatLonAltBlocks,NumClimLonAltBlocks,
                          NumClimAltBlocks,NumClimDataBlocks):
        #  #[
        MPH = self.Read_MPH()
        AuxClim_SPH = self.Read_AuxClim_SPH()
        AuxClim_DS  = self.Read_AuxClim_DS(NumClimLatLonAltBlocks,
                                           NumClimLonAltBlocks,
                                           NumClimAltBlocks,
                                           NumClimDataBlocks)
        return (MPH,AuxClim_SPH,AuxClim_DS)
        #  #]
    #  #]
        
if __name__ == "__main__":
    #  #[ the main program
    InputFile = "[undefined]"
    if ( len(sys.argv) != 2):
        #print "ERROR: no input file specified, nothing to do..."
        #print " "
        #print "Usage:"
        #print "   AuxClim_file_handling.py <AuxClim file without extension>"
        #os._exit(1)

        # for now, take a default file for testing purposes
        InputFile = "../../Test/AuxClim_file_handling/"+\
                    "AE_TEST_AUX_CLM_L2_20010312T123456_20110312T123456_0001"

    # our testfile as defined in
    # ../../AuxClim_file_handling/TestWriteAuxClimData.F90
    # defines:
    # Num_DateTime_Ranges  =  4_IntAs
    # Num_Latitude_Ranges  = 18_IntAs
    # Num_Longitude_Ranges = 36_IntAs
    # Num_Altitude_Ranges  =  4_IntAs
        
    AC = AuxClim()
    size = struct.calcsize(AC.Get_AuxClim_Data_format(4,18,36,4))
    print "struct size = ",size
    result = AC.ReadFile(InputFile,4,18,36,4)
    
    MPH         = result[0]
    AuxClim_SPH = result[1]
    AuxClim_DS  = result[2]
    
    outputfile = "result.txt"
    fd = open(outputfile,'wt')
    fd.write("-------------------------------------------\n")
    fd.write("               MPH : \n")
    fd.write("-------------------------------------------\n")
    fd.write("".join([c for c in MPH]))
    fd.write("-------------------------------------------\n")
    fd.write("               AuxClim_SPH : \n")
    fd.write("-------------------------------------------\n")
    fd.write("".join([c for c in AuxClim_SPH]))
    
    fd.write("-------------------------------------------\n")
    fd.write("               Aux Clim DS\n")
    fd.write("-------------------------------------------\n")

    pprint.pprint(AuxClim_DS,stream=fd,depth=4)

    fd.write("-------------------------------------------\n")
    fd.write("               A single Lat array\n")
    fd.write("-------------------------------------------\n")
    i_datetime  = 0
    i_longitude = 0

    pprint.pprint(AuxClim_DS[1][i_datetime][3][i_longitude][3],stream=fd)
    
    fd.close()

    print "Written selected ascii output to file: ",outputfile

    outputfile = "AuxClim_DS.txt"
    fd = open(outputfile,'wt')
    pprint.pprint(AuxClim_DS,stream=fd)
    fd.close()

    print "Written full AuxClim_DS formatted ascii output to file: ",outputfile

    outputfile = "AuxClim_DS.txt2"
    fd = open(outputfile,'wt')
    fd.write(str(AuxClim_DS))
    fd.close()

    print "Written full AuxClim_DS unformatted ascii output to file: ",outputfile

    # NOTE: reading this ascii format in python is extremely simple
    # an can be done with this oneliner:
    #exec("data = "+open("AuxClim_DS.txt").read())

    # some old tests
    #print "format1:",self.Get_ClimData_format()
    #print "format2:",self.Get_ClimAlt_Format(5)
    #print "format3:",self.Get_ClimLonAlt_Format(3,5)
    #print "format4:",self.Get_ClimLatLonAlt_format(2,3,5)
    #print "format5:",self.Get_AuxClim_DS_format(2,2,3,5)
    #print "format6:",self.Get_AuxClim_Data_format(2,2,3,5)
    
    #  #]
