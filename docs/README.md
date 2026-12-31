# Building the documentation

```
python -m pip install -r docs/requirements.txt
python -m sphinx -W -b html docs docs/_build/html
```

Open `docs/_build/html/index.html`. For a PDF, use `-b latex` and compile the result with LaTeX.

The API pages are generated from the help text of the functions in `src`. The guide pages are the Markdown files in this folder.
