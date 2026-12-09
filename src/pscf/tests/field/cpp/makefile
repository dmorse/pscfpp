include ../../../../config.mk
include $(SRC_DIR)/util/sources.mk
include $(SRC_DIR)/pscf/sources.mk
include $(SRC_DIR)/pscf/patterns.mk

TEST=$(BLD_DIR)/pscf/tests/field/cpp/Test

all: $(TEST)

$(TEST): $(TEST).o $(PSCF_LIBS)
	$(CXX) $(LDFLAGS) -o $(TEST) $(TEST).o $(LIBS)

run:    $(TEST).o $(TEST)
	@$(TEST) $(SRC_DIR)/pscf/tests/field/cpp/

run-quiet: $(TEST).o $(TEST)
	@$(TEST) $(SRC_DIR)/pscf/tests/field/cpp/ > log
	@echo `grep failed log` ", "\
              `grep successful log` "in pscf/tests/field/cpp/log" > count
	@cat count

clean-outputs:
	rm -f log count 
	rm out/*

clean:
	rm -f $(TEST).o $(TEST).d
	rm -f $(TEST)
	$(MAKE) clean-outputs

.PHONY= all run run-quiet clean-outputs clean

-include $(TEST).d
-include $(pscf_DEPS)
-include $(util_DEPS)
