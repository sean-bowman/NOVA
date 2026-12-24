# Instrument Port References

Sources for the ports pressure taps and thermocouples screw into: the dimensions of a straight-thread O-ring port, and how far a wall tap reads from the pressure it is meant to. Collected 2026-12-23.

Two questions drove the search: which public table gives every dimension a boss has to make room for, and how large a tap's error is at the wall shear of a cooling channel.

These back [src/NOVA/instrumentPorts.py](../src/NOVA/instrumentPorts.py) and its data, [instrumentPorts.json](../src/NOVA/assets/instrumentPorts.json).

---

## Parker O-Ring Handbook, ORD 5700

- **URL:** <https://wp.optics.arizona.edu/optomech/wp-content/uploads/sites/53/2016/10/Parker-O-ring-handbook.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** Every port dimension NOVA holds. Design Table 4-5 (page 4-17) is the MS33649 boss and Design Table 4-7 (page 4-19) the SAE J1926 port, by tube dash size.
- **Key findings:**
  - Size 4 in J1926 is 7/16-20 UNF-2B in a 0.828 in face, 0.547 in deep at the tap drill, with 0.454 in of full thread and a 12 degree counterbore of 0.487 in for the O-ring.
  - The same size in MS33649 is 7/16-20 UNJF-3B in a 0.728 in face.
  - Table 4-7 prints a face of 0.969 in for size 5 and 0.909 in for size 6, out of order. NOVA takes 0.969 for both, the larger.
  - Table 4-5 leaves the depth for size 5's fitting blank. NOVA takes size 4's, whose thread has the same pitch.

## SAE J1926/1, Threaded Port with O-Ring Seal in Truncated Housing, excerpt on Scribd

- **URL:** <https://www.scribd.com/document/680333616/saej1926-1v003>
- **Accessed:** 2026-12-23 (search extract)
- **Relevance:** A second reading of one row of the handbook's table, from the standard itself.
- **Key findings:**
  - The 7/16-20 row in millimeters: face 21, passage 4.5, counterbore 12.45 wide and 2.6 deep, tap drill 14 deep, full thread 11.5 deep, 12 degrees. The handbook's agree within 0.15 mm, but for the counterbore's depth of 2.4.
  - The extract has no column heads, so the columns are matched by their size.
  - On a machined face the spotface's own dimensions need not apply.

## SAE J1926/1, 2016 edition, abstract

- **URL:** <https://saemobilus.sae.org/content/j1926/1_201609>
- **Accessed:** 2026-12-23 (abstract)
- **Relevance:** What the standard itself says of where it applies.
- **Key findings:**
  - For new designs in hydraulic fluid power SAE names its metric port, J2244 (ISO 6149), over this one. NOVA holds the inch ports, which is what pressure transducers and thermocouple fittings for test stands are commonly bought with.

## Static Pressure Correction in High Reynolds Number Fully Developed Turbulent Pipe Flow, McKeon and Smits, 2002

- **URL:** <https://swh.princeton.edu/~gasdyn/mckeon&smits.pdf>
- **Accessed:** 2026-12-23
- **Relevance:** How far a wall tap reads from the static pressure. Measurement Science and Technology 13, 1608-1614.
- **Key findings:**
  - A tap reads high. The error over the wall shear stress is a function of the hole's Reynolds number, d+ = d sqrt(tau/rho) / nu.
  - Earlier work gives 3.0 wall shears at a d+ of 750 (Shaw) and 3.7 at 2000 (Franklin and Wallace). These authors measure 7.4 near 8000, still growing.
  - A hole deeper than 1.5 to 2 of its diameters reads the same as a deeper one.
