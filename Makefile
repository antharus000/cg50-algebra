#---------------------------------------------------------------------------------
# fx-CG50 add-in template, adapted from the PrizmSDK 0.6 example Makefile.
# Run it through build.ps1 or build.bat: make cannot handle the spaces in this
# project's path, so those scripts build from a temporary subst drive.
#---------------------------------------------------------------------------------
.SUFFIXES:

# The add-in's names: TARGET is the menu name and the .g3a's file name; INTERNAL is
# the OS's internal name (at most 7 capitals; the file stores it as @INTERNAL).
# build.ps1, tools/gen_icons.py and tests/run_device_tests.ps1 read these lines.
TARGET   := Algebra
INTERNAL := ALGEBRA
VERSION  := 01.00.0000

ifeq ($(strip $(FXCGSDK)),)
export FXCGSDK := $(abspath sdk/PrizmSDK-win-0.6)
endif

include $(FXCGSDK)/toolchain/prizm_rules

BUILD		:=	build
SOURCES		:=	src
DATA		:=
INCLUDES	:=

# mkg3a runs inside $(BUILD), so the icon paths are relative to that directory.
MKG3AFLAGS := -n basic:$(TARGET) -n internal:$(INTERNAL) -V $(VERSION) -i uns:../assets/unselected.bmp -i sel:../assets/selected.bmp

# -mnomacsave is needed: -mhitachi in MACHDEP makes GCC treat MACH and MACL as kept across
# every call, but the SDK's libgcc changes them in __muldf3. Without it, Vectors' plot_draw reused an
# old product as an array offset and wrote wild. tests/run_device_tests.ps1 checks this.
# -fno-tree-loop-distribute-patterns: GCC would turn byte-copy loops (bi_to_dec) into a call
# to memmove, and libc's string.o pulls in malloc, printf, stdio and their Bfile and Serial
# syscall stubs, none of which an add-in needs. run_device_tests.ps1 checks the map for libc.
CFLAGS	= -Os -Wall -Wextra $(MACHDEP) -mnomacsave -fno-tree-loop-distribute-patterns $(INCLUDE) -ffunction-sections -fdata-sections
CXXFLAGS	=	$(CFLAGS) -fno-exceptions

LDFLAGS	= $(MACHDEP) -T$(FXCGSDK)/toolchain/prizm.x -Wl,-static -Wl,-gc-sections -Wl,-Map=$(TARGET).map

LIBS	:=	 -lc -lfxcg -lgcc
LIBDIRS	:=

ifneq ($(BUILD),$(notdir $(CURDIR)))
#---------------------------------------------------------------------------------

export OUTPUT	:=	$(CURDIR)/$(BUILD)/$(TARGET)

export VPATH	:=	$(foreach dir,$(SOURCES),$(CURDIR)/$(dir))

export DEPSDIR	:=	$(CURDIR)/$(BUILD)

CFILES		:=	$(foreach dir,$(SOURCES),$(notdir $(wildcard $(dir)/*.c)))

export LD	:=	$(CC)

export OFILES	:=	$(CFILES:.c=.o)

export INCLUDE	:=	$(foreach dir,$(INCLUDES), -iquote $(CURDIR)/$(dir)) \
					$(foreach dir,$(LIBDIRS),-I$(dir)/include) \
					-I$(CURDIR)/$(BUILD) -I$(LIBFXCG_INC)

export LIBPATHS	:=	$(foreach dir,$(LIBDIRS),-L$(dir)/lib) \
					-L$(LIBFXCG_LIB)

.PHONY: all clean

all: $(BUILD)
	@make --no-print-directory -C $(BUILD) -f $(CURDIR)/Makefile

$(BUILD):
	@mkdir $@

export CYGWIN := nodosfilewarning
clean:
	$(call rmdir,$(BUILD))

#---------------------------------------------------------------------------------
else

DEPENDS	:=	$(OFILES:.o=.d)

$(OUTPUT).g3a: $(OUTPUT).bin
$(OUTPUT).bin: $(OFILES)

-include $(DEPENDS)

#---------------------------------------------------------------------------------
endif
