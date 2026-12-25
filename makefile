##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of HQPBlock                                                     #
#                                                                            #
#   Note that $(SMS++INC) is assumed to include any -I directive             #
#   corresponding to external libraries needed by SMS++, at least to the     #
#   extent in which they are needed by the parts of SMS++ used by            #
#   HQPBlock.                                                                #
#                                                                            #
#   Input:  $(CC)        = compiler command                                  #
#           $(SW)        = compiler options                                  #
#           $(SMS++INC)  = the -I$( core SMS++ directory )                   #
#           $(SMS++OBJ)  = the libSMS++ library itself                       #
#           $(HQPBkSDR)  = the directory where the source is                 #
#           $(libDAQPINC) = the -I$( DAQP library ), if DAQP is installed    #
#                                                                            #
#   Output: $(HQPBkOBJ)  = the final object(s) / library                     #
#           $(HQPBkH)    = the .h files to include                           #
#           $(HQPBkINC)  = the -I$( source directory )                       #
#                                                                            #
#   HQPDAQPSolver is built only if DAQP, with the weights of its soft        #
#   constraints, is installed in $(DAQP_ROOT) [see extlib/makefile-libDAQP], #
#   and where the library of the module is made it is a plugin of its own    #
#   [see makefile-shared of SMS++].                                          #
#                                                                            #
#                             Antonio Frangioni                              #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################

# macros to be exported - - - - - - - - - - - - - - - - - - - - - - - - - - -

HQPBkOBJ = $(HQPBkSDR)/obj/HQPBlock.o $(HQPBkSDR)/obj/HQPDistBlock.o \
	$(HQPBkSDR)/obj/HQPSolver.o $(HQPBkSDR)/obj/HQPStageSolver.o \
	$(HQPBkSDR)/obj/StageEQP.o

HQPBkINC = -I$(HQPBkSDR)/include

HQPBkH   = $(HQPBkSDR)/include/HQPBlock.h \
	$(HQPBkSDR)/include/HQPDistBlock.h $(HQPBkSDR)/include/HQPSolver.h \
	$(HQPBkSDR)/include/HQPStageSolver.h $(HQPBkSDR)/include/StageEQP.h

# non-empty if and only if DAQP is installed in $(DAQP_ROOT), which is set by
# extlib/makefile-libDAQP, and has daqp_set_soft_weights()
HQPBkDAQP := $(wildcard $(subst $\",,$(DAQP_ROOT))/include/daqp/api.h)
ifneq ($(HQPBkDAQP),)
    HQPBkDAQP := $(shell grep -l daqp_set_soft_weights "$(HQPBkDAQP)")
endif

# HQPDAQPSolver is in $(HQPBkOBJ), with DAQP in $(HQPBkPLGLIB), and where
# the library of the module is made it goes in a plugin of its own instead
# [see SMSppSOplugin in makefile-shared of SMS++]
HQPBkPLGLIB =
ifneq ($(HQPBkDAQP),)
    $(eval $(call SMSppSOplugin,HQPBk,$(HQPBkSDR),HQPDAQPSolver, \
	$(HQPBkSDR)/obj/HQPDAQPSolver.o,$(libDAQPLIB)))
    HQPBkH += $(HQPBkSDR)/include/HQPDAQPSolver.h
endif

# the C++20 module [see makefile-mod of SMS++] - - - - - - - - - - - - - - -
# the prefixes of the modules of the dependencies (e.g., UCBck) go in place
# of SMS++

$(eval $(call SMSppMODrule,HQPBk,$(HQPBkSDR),HQPBlock,\
	smspp.hqpblock,SMS++))

# clean - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(HQPBkOBJ) $(HQPBkSDR)/*~

# dependencies: every .o from its .cpp + every recursively included .h- - - -

$(HQPBkSDR)/obj/HQPBlock.o: $(HQPBkSDR)/src/HQPBlock.cpp \
	$(HQPBkSDR)/include/HQPBlock.h $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(HQPBkSDR)/src/HQPBlock.cpp -o $@ \
	$(HQPBkINC) $(SMS++INC) $(SW)

$(HQPBkSDR)/obj/HQPDistBlock.o: $(HQPBkSDR)/src/HQPDistBlock.cpp \
	$(HQPBkSDR)/include/HQPDistBlock.h $(HQPBkSDR)/include/HQPBlock.h \
	$(SMS++H) $(SMS++OBJ)
	$(CC) -c $(HQPBkSDR)/src/HQPDistBlock.cpp -o $@ \
	$(HQPBkINC) $(SMS++INC) $(SW)

$(HQPBkSDR)/obj/HQPSolver.o: $(HQPBkSDR)/src/HQPSolver.cpp \
	$(HQPBkSDR)/include/HQPSolver.h $(HQPBkSDR)/include/HQPBlock.h \
	$(SMS++H) $(SMS++OBJ)
	$(CC) -c $(HQPBkSDR)/src/HQPSolver.cpp -o $@ \
	$(HQPBkINC) $(SMS++INC) $(SW)

$(HQPBkSDR)/obj/HQPStageSolver.o: $(HQPBkSDR)/src/HQPStageSolver.cpp \
	$(HQPBkSDR)/include/HQPStageSolver.h $(HQPBkSDR)/include/StageEQP.h \
	$(HQPBkSDR)/include/HQPBlock.h $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(HQPBkSDR)/src/HQPStageSolver.cpp -o $@ \
	$(HQPBkINC) $(SMS++INC) $(SW)

$(HQPBkSDR)/obj/StageEQP.o: $(HQPBkSDR)/src/StageEQP.cpp \
	$(HQPBkSDR)/include/StageEQP.h $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(HQPBkSDR)/src/StageEQP.cpp -o $@ \
	$(HQPBkINC) $(SMS++INC) $(SW)

ifneq ($(HQPBkDAQP),)
$(HQPBkSDR)/obj/HQPDAQPSolver.o: $(HQPBkSDR)/src/HQPDAQPSolver.cpp \
	$(HQPBkSDR)/include/HQPDAQPSolver.h $(HQPBkSDR)/include/HQPSolver.h \
	$(HQPBkSDR)/include/HQPBlock.h $(SMS++H) $(SMS++OBJ)
	$(CC) -c $(HQPBkSDR)/src/HQPDAQPSolver.cpp -o $@ \
	$(HQPBkINC) $(SMS++INC) $(libDAQPINC) $(SW)
endif

########################## End of makefile ###################################
