## Project Name: CIFT2
# Author: Sandesh Sanjay Salunke 
# Email: sandesh.salunke@iucaa.in
# Purpose: Make a web application for the CIFT2 project. 
# Description: This script initializes a Flask web application for the CIFT2 project, 
#              make it modular for any future changes, every action can be done through the web app.
#              sets up database connections, and configures routes in a modular way for easy access and debugging.
#              The application uses SQLite for database management and Flask for web framework.
# Version: 1.0
# Date: March 6, 2025
# Dependencies: Flask, HTML, CSS, JavaScript, SQLite3
# License: None
# Repository:https://github.com/GauravW/CZTI-fast-transients/tree/130-rewrite-blind-searches/ 

from flask import Flask
from flask_mail import Mail
from flask_login import LoginManager
from .database import AuthDatabaseManager, EventDatabaseManager
from .routes import configure_routes
from .auth import auth
from .admin import admin_bp
from .inspect import inspect_bp
from .external_events import external_events_bp
import os
from .config import event_db_path, auth_db_path, base_dir, ip_address, port
import logging

app = Flask(__name__)
app.secret_key = "my_simple_secret"

# Flask-Login setup
# login_manager = LoginManager()
# login_manager.init_app(app)
# login_manager.login_view = 'auth.login'

# Flask-Mail setup
app.config['MAIL_SERVER'] = '10.10.10.102'  # Local SMTP server IP
app.config['MAIL_PORT'] = 25
app.config['MAIL_USE_TLS'] = False
app.config['MAIL_USE_SSL'] = False
app.config['MAIL_USERNAME'] = None
app.config['MAIL_PASSWORD'] = None
app.config['MAIL_DEFAULT_SENDER'] = 'cztipoc@iucaa.in'  # Use a valid sender for your domain
mail = Mail(app)
#CdZnTiP0(1uc@a
# Logging setup
logging.basicConfig(
    level=logging.INFO,  # or logging.DEBUG
    format='%(asctime)s [%(levelname)s] %(name)s: %(message)s',
    handlers=[
        logging.FileHandler("app.log"),  # Logs to file
        logging.StreamHandler()          # Also logs to console
    ]
)

# Initialize database managers with Debugging Output
# print("Initializing Authentication Database...")
auth_db_manager = AuthDatabaseManager(auth_db_path)
# print("Auth Database Ready!")

# print("Initializing Event Database...")
event_db_manager = EventDatabaseManager(event_db_path)
# print("Event Database Ready!")

# Register authentication and admin blueprints
app.register_blueprint(auth, url_prefix="/auth")
app.register_blueprint(admin_bp, url_prefix="/admin")
app.register_blueprint(inspect_bp)
app.register_blueprint(external_events_bp)
# Configure application routes
configure_routes(app, auth_db_manager, event_db_manager)

if __name__ == "__main__":
    print("Starting Flask App...")
    app.run(debug=True, host="0.0.0.0", port=port)
