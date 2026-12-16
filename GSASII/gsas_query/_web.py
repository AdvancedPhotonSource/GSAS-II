"""Entry point for `gsas2-query-web` console script."""

import os


def main():
    import uvicorn
    from .app import app

    # Listen on the local machine only, unless HOST is set explicitly (e.g.
    # HOST=0.0.0.0 to serve other users on the network).
    host = os.environ.get("HOST", "127.0.0.1")
    port = int(os.environ.get("PORT", "8000"))
    uvicorn.run(app, host=host, port=port)


if __name__ == "__main__":
    main()
