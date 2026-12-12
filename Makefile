CPP=g++
CARGS=-std=c++17 -O3 -g0 -m64
PAGMOINC=-I /opt/pagmo/include -I /opt/boost/include -L /opt/pagmo/lib -Wl,-R/opt/pagmo/lib -lpagmo -ltbb -pthread
INC=-I src $(PAGMOINC)
MKDIR=mkdir -p
RM=rm -rf
SRC=$(CURDIR)/src
BIN=$(CURDIR)/bin
# The directory instance_test reads the 130 instances from.
INSTANCES_DIR ?= results/instances

.PHONY : all tests execs clean instance_test weighted_sum_solver_test \
         hypervolume_test indicators_test instance_parser_exec \
         weighted_sum_solver_exec hypervolume_calculator_exec \
         indicator_calculator_exec instance_generator_exec

# The first rule is the default, so a bare `make` builds instead of cleaning.
all : execs tests

clean :
	@echo "--> Cleaning compiled..."
	$(RM) $(BIN)
	@echo

# -MMD -MP: header changes rebuild the objects that include them.
$(BIN)/%.o : $(SRC)/%.cpp
	@echo "--> Compiling $<..."
	$(MKDIR) $(@D)
	$(CPP) $(CARGS) -MMD -MP -c $< -o $@ $(INC)
	@echo

-include $(shell find $(BIN) -name '*.d' 2>/dev/null)

$(BIN)/test/instance_test : $(BIN)/instance/instance.o \
                            $(BIN)/test/instance_test.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

# Tests run on every invocation.
instance_test : $(BIN)/test/instance_test
	@echo "--> Running test..."
	$(BIN)/test/instance_test $(INSTANCES_DIR)
	@echo

$(BIN)/test/weighted_sum_solver_test : $(BIN)/instance/instance.o \
                                       $(BIN)/solver/weighted_sum_solver.o \
                                       $(BIN)/test/weighted_sum_solver_test.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

weighted_sum_solver_test : $(BIN)/test/weighted_sum_solver_test
	@echo "--> Running test..."
	$(BIN)/test/weighted_sum_solver_test
	@echo

$(BIN)/test/hypervolume_test : $(BIN)/utils/hypervolume.o \
                               $(BIN)/test/hypervolume_test.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

hypervolume_test : $(BIN)/test/hypervolume_test
	@echo "--> Running test..."
	$(BIN)/test/hypervolume_test
	@echo

$(BIN)/test/indicators_test : $(BIN)/instance/instance.o \
                              $(BIN)/utils/hypervolume.o \
                              $(BIN)/utils/indicators.o \
                              $(BIN)/test/indicators_test.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

indicators_test : $(BIN)/test/indicators_test
	@echo "--> Running test..."
	$(BIN)/test/indicators_test
	@echo

$(BIN)/exec/instance_parser_exec : $(BIN)/utils/argument_parser.o \
                                   $(BIN)/instance/instance.o \
                                   $(BIN)/exec/instance_parser_exec.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

instance_parser_exec : $(BIN)/exec/instance_parser_exec

$(BIN)/exec/weighted_sum_solver_exec : $(BIN)/utils/argument_parser.o \
                                       $(BIN)/instance/instance.o \
                                       $(BIN)/solver/weighted_sum_solver.o \
                                       $(BIN)/exec/weighted_sum_solver_exec.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

weighted_sum_solver_exec : $(BIN)/exec/weighted_sum_solver_exec

$(BIN)/exec/hypervolume_calculator_exec : $(BIN)/utils/argument_parser.o \
                                          $(BIN)/utils/hypervolume.o \
                                          $(BIN)/utils/snapshots.o \
                                          $(BIN)/exec/hypervolume_calculator_exec.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

hypervolume_calculator_exec : $(BIN)/exec/hypervolume_calculator_exec

$(BIN)/exec/indicator_calculator_exec : $(BIN)/utils/argument_parser.o \
                                        $(BIN)/instance/instance.o \
                                        $(BIN)/utils/hypervolume.o \
                                        $(BIN)/utils/indicators.o \
                                        $(BIN)/utils/snapshots.o \
                                        $(BIN)/exec/indicator_calculator_exec.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

indicator_calculator_exec : $(BIN)/exec/indicator_calculator_exec

$(BIN)/exec/instance_generator_exec : $(BIN)/utils/argument_parser.o \
                                      $(BIN)/exec/instance_generator_exec.o
	@echo "--> Linking objects..."
	$(CPP) -o $@ $^ $(CARGS) $(INC)
	@echo

instance_generator_exec : $(BIN)/exec/instance_generator_exec

tests : instance_test \
        weighted_sum_solver_test \
        hypervolume_test \
        indicators_test

execs : instance_parser_exec \
        weighted_sum_solver_exec \
        hypervolume_calculator_exec \
        indicator_calculator_exec \
        instance_generator_exec
