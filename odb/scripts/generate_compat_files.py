import sys
import glob
import argparse

class Table(object):
   name        = ""
   isArray     = False
   arrDim      = None
   needs_postproc = False

   def __init__(self):
      self.name        = ""
      self.isArray     = False
      self.arrDim      = None
      self.needs_postproc = False

   def __str__(self):
      return "Table :: " + self.name + " :: " + " Dims : "+str(self.arrDim) + self.description


class Column(object):
   name        = ""
   table       = None
   type        = ""
   description = ""
   isArray     = False
   arrDim      = None
   needs_postproc = False
   
   def __init__(self):
      self.name        = ""
      self.table       = None
      self.type        = ""
      self.description = ""
      self.isArray     = False
      self.arrDim      = None
      self.needs_postproc = False

   def __str__(self):
      return "Column :: " + self.name + " Type : " + self.type + " :: " + " Dims : "+str(self.arrDim) + self.description 


def detect_variable_declaration(line,var_dict):
    if (line.lower().split()[0] == "set"):
        varname = line.split()[1]
        varvalue = line.split("=")[1].replace(";","").split("//")[0]
        try:
            var_dict[varname] = varvalue
        except:
            pass   # a few nasty ifdef values passed in can't be dealt with this way so skip them

def detect_table_definition_start(line):
    inside_table_definition = False
    current_table = None

    if ("create table" in line.lower()):
        inside_table_definition = True

        current_table = Table()

        # Extract table name
        current_table.name = line.lower().split("create table")[1].split()[0].split("[")[0]

        # Detect table arrays
        if("[" in line):
            current_table.isArray = True
            
            # Extract array dimensions
            current_table.arrDim = line.split("[")[1].split("]")[0].replace("1:","")

            # Detect if variable used in array dimension specification
            if("$" in current_table.arrDim):
                current_table.needs_postproc = True

    return inside_table_definition, current_table

def detect_end_table_definition(line):
    return (");" in line)

def parse_column_definitions(line,current_table):
    mycol = Column()

    mycol.table = current_table

    # Extract column name
    colname = line.split()[0]

    # Detect array column (from column name)
    if "[" and "]" in colname:
        contents = colname.split("[")
        colname = contents[0]
        coldims = contents[1].split("]")[0].replace("1:","")
        mycol.isArray = True
        mycol.arrDim  = coldims

        # Detect variable in array dimensions specification
        if "$" in mycol.arrDim:
            mycol.needs_postproc = True

    mycol.name = colname.lower()

    # Extract column type
    mycol.type = line.split()[1].replace(',','')

    # Detect TYPEOF() statements
    if "typeof" in mycol.type.lower():
        mycol.needs_postproc = True

    # Extract column description
    contents = line.split("//")
    if len(contents)>1:
        mycol.description = line.split("//")[1]

    return mycol


def evaluate_expression(arrDim,var_dict):
    #TODO: tidy up
    if("+" in arrDim):
        items = arrDim.split("+")
        if items[0].isdigit():
            expression = items[0] + "+" + var_dict[items[1]]
        elif items[1].isdigit():
            expression = items[1] + "+" + var_dict[items[0]]
    elif("-" in arrDim):
        items = arrDim.split("-")
        if items[0].isdigit():
            expression = items[0] + "-" + var_dict[items[1]]
        elif items[1].isdigit():
            expression = var_dict[items[0]] + "-" + items[1]

    return eval(expression)

def back_process_columns(col_dict,var_dict):
    for key,value in col_dict.items():
        if value.needs_postproc:

            # Columns which specified type as TYPEOF(other_column)
            if "TYPEOF" in value.type:
                # look up type of the specified column
                required_col = value.type.split("TYPEOF(")[1].replace(")","")
                if required_col in col_dict:
                    col_dict[key].type = col_dict[required_col].type
                    col_dict[key].needs_postproc = False
                else:
                    print "ERROR: column specified in TYPEOF statement was not found elsewhere ",required_col
                    sys.exit(1)

            # Columns with dimensions written in terms of variables
            elif "$" in value.arrDim:
                # Some dimensions are written as expressions which need evaluating
                if("+" in value.arrDim)or("-" in value.arrDim):
                    result = evaluate_expression(value.arrDim,var_dict)
                    col_dict[key].arrDim = str(result)
                # Otherwise, just take the value from the variable value
                else:
                    col_dict[key].arrDim = var_dict[value.arrDim].replace(" ","").replace("\n","")
                    col_dict[key].needs_postproc = False
            else:
                print "ERROR: something has gone wrong - you shouldn't get here. ",key,value

        if value.table.needs_postproc:
           if "$" in value.table.arrDim:
              # Take the value from the variable value
              col_dict[key].table.arrDim = var_dict[value.table.arrDim].replace(" ","").replace("\n","")
              col_dict[key].table.needs_postproc = False



def parse(file,col_dict,var_dict):
    f = open(file,"r")
    inside_table_definition = False
    for line in f:

        # Skip empty lines
        if line.replace(" ","").replace("\n","").replace("\t","") == "":
            continue

        # Skip comment lines
        if line.split()[0] == "//":
            continue

        # Detect variable declaration
        detect_variable_declaration(line,var_dict)

        # Detect beginning of table definition
        if not inside_table_definition:
            inside_table_definition, current_table = detect_table_definition_start(line)

            if inside_table_definition:
                continue  # skip onto the next line

        # Detect end of table definition
        if inside_table_definition:
            end_detected = detect_end_table_definition(line)
            if end_detected:
                inside_table_definition = False
                current_table = None

        # Parse columns inside table definition
        if inside_table_definition:
            mycol = parse_column_definitions(line,current_table)

            # Store column in dictionary
            tag = mycol.name+"@"+mycol.table.name
            col_dict[tag] = mycol

    f.close()

def create_ifsobs_h(col_dict):
    ###################################################
    # 1. declarations
    ###################################################

    #   compat_mdb_members.h
    f = open("compat_mdb_members.h","w")
    for colname,col in col_dict.items():
        if not col.isArray and not col.table.isArray and not col.type == "@LINK":
            f.write("integer(kind=jpin)  ::  " + col.name + "_at_" + col.table.name + " = -1\n")
    f.close()

    #   compat_mdb_col_array_members.h
    f = open("compat_mdb_col_array_members.h","w")
    for colname,col in col_dict.items():
        if col.isArray and not col.table.isArray and not col.type == "@LINK":
            f.write("integer(kind=jpin)  ::  " + col.name + "_at_" + col.table.name + "(" + col.arrDim + ") = -1\n")
    f.close()

    #   compat_mdb_table_array_members.h
    f = open("compat_mdb_table_array_members.h","w")
    for colname,col in col_dict.items():
        if col.table.isArray and not col.type == "@LINK":
            if col.isArray:
                f.write("integer(kind=jpin)  ::  " + col.name + "_at_" + col.table.name + "(" + col.arrDim + "," + col.table.arrDim + ") = -1\n")
            else:
                f.write("integer(kind=jpin)  ::  " + col.name + "_at_" + col.table.name + "(" + col.table.arrDim + ") = -1\n")
    f.close()

    ###################################################
    # 2. filling values
    ###################################################

    #   compat_fill_mdb_members.h   
    f = open("compat_fill_mdb_members.h","w")
    for colname,col in col_dict.items():
        if not col.isArray and not col.table.isArray and not col.type == "@LINK":
            f.write('case("'+colname+'")\n')
            f.write('   this%' + col.name + "_at_" + col.table.name + " = i\n")
    f.close()


    #   compat_fill_mdb_col_array_members.h
    f = open("compat_fill_mdb_col_array_members.h","w")
    for colname,col in col_dict.items():
        if col.isArray and not col.table.isArray and not col.type == "@LINK":
            for i in xrange(int(col.arrDim)):
                f.write('case("'+col.name+'_'+str(i+1)+'@'+col.table.name+'")\n')
                f.write('   this%' + col.name + '_at_' + col.table.name + '(' + str(i+1) + ') = i\n')
    f.close()


    #   compat_fill_mdb_table_array_members.h
    f = open("compat_fill_mdb_table_array_members.h","w")
    for colname,col in col_dict.items():
        if col.table.isArray and not col.type == "@LINK":
            if col.isArray:
                for i in xrange(int(col.arrDim)):
                    column_name_stub = col.name + "_" + str(i+1) + "@" + col.table.name + "_"
                    f.write("if (this%colnames(i)(1:" + str(len(column_name_stub)) + ') == "' + column_name_stub + '")then\n')
                    f.write("   read(this%colnames(i)(" + str(len(column_name_stub)+1) + ":),*) i_tindex\n")
                    f.write("   this%" + col.name + "_at_" + col.table.name + "(" + str(i+1) + ",i_tindex) = i\n")
                    f.write("end if\n")
            else:
                column_name_stub = col.name + "@" + col.table.name + "_"
                f.write("if (this%colnames(i)(1:" + str(len(column_name_stub)) + ') == "' + column_name_stub + '")then\n')
                f.write("   read(this%colnames(i)(" + str(len(column_name_stub)+1) + ":),*) i_tindex\n")
                f.write("   this%" + col.name + "_at_" + col.table.name + "(i_tindex) = i\n")
                f.write("end if\n")
    f.close()

    return

if __name__ == "__main__":

    # Parse user argument
    parser = argparse.ArgumentParser()
    parser.add_argument("input",  help="input branch directory name")
    args = parser.parse_args()

    branchdir = args.input

    col_dict = {}
    var_dict = {}

    filelist = glob.glob(branchdir+'/odb/ddl/*h')

    # Extract TABLE definitions from source code
    for file in filelist:
        parse(file,col_dict,var_dict)
    
    # Post-process array columns that used a variable in the declation to define their dimensions
    back_process_columns(col_dict,var_dict)

    # Create required ifsobs compatibility mode .h files
    create_ifsobs_h(col_dict)

    print 'Processing complete.'
    print 'Suggest you run the following to check that the script has produced senisble output:'
    print 'tkdiff ' + branchdir + '/odb/include/compat_mdb_members.h compat_mdb_members.h'
    print 'tkdiff ' + branchdir + '/odb/include/compat_fill_mdb_members.h compat_fill_mdb_members.h'
    print 'tkdiff ' + branchdir + '/odb/include/compat_mdb_col_array_members.h compat_mdb_col_array_members.h'
    print 'tkdiff ' + branchdir + '/odb/include/compat_fill_mdb_col_array_members.h compat_fill_mdb_col_array_members.h'
    print 'tkdiff ' + branchdir + '/odb/include/compat_mdb_table_array_members.h compat_mdb_table_array_members.h'
    print 'tkdiff ' + branchdir + '/odb/include/compat_fill_mdb_table_array_members.h compat_fill_mdb_table_array_members.h'



