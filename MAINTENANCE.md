# Maintaining the notes

The editable sources, landing pages and PDFs in this repository are authoritative. The website repository holds publication copies and forwarding pages at the old source locations.

For an update, edit and build the note in its folder. Follow its source guide for any relevant mathematical checks. Update the dated changelog and source checksum manifest, and rebuild its source ZIP without including the generated PDF, ZIP or TeX build files. Keep the PDF and archive filenames stable for minor edits. Increment the public version only for a substantive revision.

Copy the finished PDF and source ZIP to `assets/research-notes/` in `stuartah/stuartah.github.io`. Update the website summary only when needed, then run its existing build and checks before publication. Its GitHub links point to the note pages here. Preserve the website's original PDF URLs.

The initial migration used the website repository at commit `17cf9e39c25ca638a77b19e8d67fdc1e126fa554`. It changed documentation and source packaging, with no mathematical or PDF edits.
