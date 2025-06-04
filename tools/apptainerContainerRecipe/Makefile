IMAGES = CLASSIC_container.sif
all: $(IMAGES)

%.sif: %.def
	$(RM) $@
	apptainer build --fakeroot $@ $^

clean:
	$(RM) -f $(IMAGES)
