# Data files

Place only data that has been reviewed and approved for public release in this directory. The repository is public, so files uploaded here can be downloaded by anyone.

## Suggested organization

```text
data/
  raw/          # only if approved for public release
  processed/    # analysis-ready or processed datasets
  metadata/     # data dictionary, variable descriptions, provenance
```

Use descriptive filenames and document each file's format, source, processing, units, missing-value conventions, and relationship to the analyses. Include a data dictionary (CSV, TSV, or Markdown) for tabular data. Do not include participant identifiers or sensitive information. For restricted human-subject data, do not upload the dataset; link to the approved controlled-access repository and explain how eligible researchers can request access.

## Uploading files

On GitHub, open the repository, choose **Add file → Upload files**, select files, review the file list, and commit the upload. You can also add files using Git from your computer:

```bash
git clone https://github.com/lurialeslie/intestinal-carriage.git
cd intestinal-carriage
mkdir -p data/processed data/metadata
# Copy approved files into the appropriate folder, then:
git add data/
git commit -m "Add approved research data"
git push
```

GitHub's browser upload is intended for smaller files; files larger than 100 MB cannot be pushed normally. For large files, consider Git LFS or an established research data repository. Check repository and Git LFS storage limits before uploading. If using a separate repository, add its stable link and access instructions here.
